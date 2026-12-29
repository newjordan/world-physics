use super::*;

/// The grid covers the sphere once: its cells' solid angles sum to 4 pi, every centre lies in its own cell, and every
/// cell has eight neighbours but the eight at the cube's corners, which have seven.
#[test]
fn the_grid_covers_the_sphere_once() {
    let g = Grid::new(16);
    let total: f64 = g.sr.iter().sum();
    assert!((total - 4.0 * std::f64::consts::PI).abs() < 1e-9, "solid angle {total}");
    for c in 0..g.centre.len() {
        assert_eq!(g.cell_of(g.centre[c]), c);
    }
    // every neighbour is mutual, and the nearest eight are the edge and corner cells (seven at the cube's corners)
    for c in 0..g.centre.len() {
        assert!(g.near[c].len() >= 7, "cell {c} has {} neighbours", g.near[c].len());
        let far = g.near[c].iter().map(|&k| angle(g.centre[c], g.centre[k as usize])).fold(0.0, f64::max);
        assert!(far < 1.75 * g.sr[c].sqrt(), "cell {c}'s farthest neighbour {far}");
        assert!(g.near[c].iter().all(|&k| g.near[k as usize].contains(&(c as u32))), "cell {c}'s neighbours are mutual");
    }
    let sevens = g.near.iter().filter(|v| v.len() == 7).count();
    let (lo, hi) = g.sr.iter().fold((f64::MAX, 0.0f64), |a, &s| (a.0.min(s), a.1.max(s)));
    println!("[globe] n = 16: {} cells, solid angle {total:.12}, largest/smallest cell {:.3}, {sevens} cells with seven neighbours", g.centre.len(), hi / lo);
}

/// A rigid turn keeps every parcel a parcel: with one plate nothing meets, nothing parts, and the book stands.
#[test]
fn one_plate_turning_makes_and_takes_nothing() {
    let mut g = Globe::start(7, 16, Facts::earth());
    g.driven = false;
    for q in g.parcels.iter_mut() {
        q.plate = 0;
    }
    g.plates[0].pole = norm([0.3, -0.2, 1.0]);
    g.plates[0].omega = 0.004;
    let n0 = g.parcels.len();
    for _ in 0..40 {
        g.step(1.0);
    }
    assert_eq!(g.parcels.len(), n0, "a rigid world's parcels are all kept and none made");
    assert_eq!(g.book(), g.book0);
}

fn print_rows(tag: &str, g: &Globe) {
    for r in &g.rows {
        println!(
            "[globe {tag}] e{:>2} t {:>6.0} Myr: sea {:>6.0} m, land {:.3}, ocean depth {:>5.0} m, land height {:>5.0} m, floor oldest {:>5.1} median {:>5.1} p99 {:>5.1} Myr, made {:.2} km2/yr, RMS {:.1} mm/yr, thickest crust {:>5.1} km, {} parcels; shelf {:.3} (ETOPO1's 0..-200 m 0.053), continent dry {:.3} (Cogley 0.69), continents' mean height {:>4.0} m",
            r.epoch, r.time_myr, r.sea_m, r.land_share, r.mean_ocean_depth_m, r.mean_land_m, r.oldest_floor_myr, r.median_floor_myr, r.p99_floor_myr, r.made_km2_yr, r.rms_mm_yr, r.thickest_m / 1000.0, r.parcels, r.shelf_share, r.cont_dry_share, r.mean_cont_m
        );
    }
    let (cs, cf, ca) = clift_per_km();
    for r in &g.rows {
        // per km of the trench as a line (`Row::trench_line_km`)
        let per = |v: f64| if r.trench_line_km > 0.0 { v * 1.0e9 / r.trench_line_km / 1.0e3 } else { 0.0 };
        println!(
            "[globe {tag} crust] e{:>2}: continent {:.3e} km3 (arc-made {:.2}), on {:.3} of the surface; km3/yr worn {:.2}, sediment down {:.2}, kept in wedges {:.2}, forearc down {:.2}, arc made {:.2}; plate down {:.2} km2/yr at {:.0} Myr; trench {:.0} km (as a line {:.0} km, closing {:.0} mm/yr); {} plates; per km of trench, km3/km/Myr: sediment down {:.1} (Clift {cs:.1}), forearc {:.1} ({cf:.1}), arc {:.1} ({ca:.1}); {} margins started, {} continents rifted, warmest mantle under a continent {:.0} K",
            r.epoch, r.cont_km3, r.cont_arc_share, r.cont_area_share, r.worn_km3_yr, r.sed_down_km3_yr, r.accreted_km3_yr, r.forearc_km3_yr, r.arc_km3_yr, r.down_km2_yr, r.down_age_myr, r.trench_km, r.trench_line_km, if r.trench_line_km > 0.0 { r.down_km2_yr / r.trench_line_km * 1.0e6 } else { 0.0 }, r.plates, per(r.sed_down_km3_yr), per(r.forearc_km3_yr), per(r.arc_km3_yr), r.initiations, r.rifts, r.warmest_k
        );
    }
}

/// The floor's area by age against the measured triangle: Becker, Conrad, Buffett & Muller 2009's fit to Muller et
/// al. 2008's age grid, dA/dt = C0 (1 - t/tau_m), C0 3.12 km2/yr, tau_m 179 Myr (`plate-cooling.md` 2d); and the same
/// triangle with this globe's own production and ocean area (tau_m = 2 A / C0).
fn print_ages(tag: &str, g: &Globe, made_km2_yr: f64) -> f64 {
    let bins = g.age_area(20.0, 20);
    let ocean: f64 = bins.iter().sum::<f64>() * 1.0e-6;
    let tm_own = 2.0 * ocean / (made_km2_yr * 1.0e6);
    let tri = |c0: f64, tm: f64, a: f64, b: f64| -> f64 {
        let (a, b) = (a.min(tm), b.min(tm));
        c0 * 1.0e6 * ((b - a) - (b * b - a * a) / (2.0 * tm))
    };
    let mut misfit = 0.0;
    for (k, &v) in bins.iter().enumerate() {
        let (a, b) = (20.0 * k as f64, 20.0 * (k + 1) as f64);
        let own = tri(made_km2_yr, tm_own, a, b);
        misfit += (v * 1.0e-6 - own).abs();
        println!("[globe {tag} ages] {a:>4.0}-{b:<4.0} Myr: {:>6.1}e6 km2 (own triangle {:>6.1}e6, Becker {:>6.1}e6)", v * 1.0e-12, own * 1.0e-6, tri(3.12, 179.0, a, b) * 1.0e-6);
    }
    println!("[globe {tag} ages] ocean {ocean:.3e} km2, own tau_m {tm_own:.0} Myr; |floor - own triangle| summed = {:.3} of the ocean", misfit / ocean);
    misfit / ocean
}

/// Our Earth at today's heat through the realm's history: the continental book is exact every step, the sea holds the
/// world's water, and the emergent land share, ocean depth, oldest floor and area made are printed against the
/// measurements (NOAA: land 0.29, ocean 3688 m, land 797 m; Bird 2003: 3.0 km2/yr at ridges; oldest floor 180 Myr).
#[test]
fn earth_the_book_is_exact_and_the_sea_holds_the_water() {
    let mut g = Globe::start(3, 32, Facts::earth());
    let mut steps = 0;
    g.run_with(|g| {
        steps += 1;
        assert_eq!(g.book(), g.book0, "the continental book at step {steps}");
    });
    assert_eq!(g.rows.len(), EPOCHS);
    let r2 = g.facts.radius_m * g.facts.radius_m;
    // GLOBE LAND v18: the globe's own dry heights per cell (`dries`: the owner's column on the raster, with the first continents' compensation,
    // the thermal columns' lift and the covers under the flipped default), not the owner parcel's bare `dry_m`
    let water: f64 = g.dries().iter().enumerate().map(|(c, &z)| if z < g.sea_m { g.grid.sr[c] * r2 * RHO_M * (g.sea_m - z) / (RHO_M - RHO_W) } else { 0.0 }).sum();
    assert!((water / g.facts.water_m3 - 1.0).abs() < 1e-9, "the sea holds {water:e} of {:e} m3", g.facts.water_m3);
    print_rows("earth", &g);
    let last = g.rows.last().unwrap();
    println!(
        "[globe earth] present vs measured: land {:.3} (NOAA 0.29), ocean depth {:.0} m (3688), land height {:.0} m (797), oldest floor {:.0} Myr (180), made {:.2} km2/yr (Bird ridges 3.01, law {:.2}); sediment down {:.3e} km3, forearc down {:.3e} km3, arc crust made {:.3e} km3, continental crust now {:.3e} km3 (start {:.3e}); {steps} steps; {} margins started, {} doubles",
        last.land_share,
        last.mean_ocean_depth_m,
        last.mean_land_m,
        last.oldest_floor_myr,
        last.made_km2_yr,
        g.facts.tect[0].area_km2_yr,
        g.down_m3 as f64 * 1e-9,
        g.eroded_m3 as f64 * 1e-9,
        g.arc_m3 as f64 * 1e-9,
        g.parcels.iter().map(|q| q.cont_m3 as f64).sum::<f64>() * 1e-9,
        g.facts.cont_m3 * 1e-9,
        g.ledger.initiations,
        g.ledger.doubles
    );
    let qs = g.age_quantiles(&[0.25, 0.5, 0.75, 0.9, 0.99]);
    println!("[globe earth] sea-floor age quantiles by area (Myr): 25% {:.0}, 50% {:.0}, 75% {:.0}, 90% {:.0}, 99% {:.0} (a triangle to 180 Myr: median 53)", qs[0], qs[1], qs[2], qs[3], qs[4]);
    print_ages("earth", &g, last.made_km2_yr);
    let speeds: Vec<f64> = g.plates.iter().map(|p| p.omega.abs() * g.facts.radius_m * 1e-3).collect();
    println!("[globe earth] plates' top speed at their equator, mm/yr: {speeds:.0?}");
}

/// The realm's own world (seed 22) through its history: the book is exact and a row is kept per epoch.
#[test]
fn seed_22_runs_its_history_with_the_book_exact() {
    let mut g = Globe::start(22, 32, Facts::of_seed(22));
    g.run();
    assert_eq!(g.book(), g.book0);
    assert_eq!(g.rows.len(), EPOCHS);
    println!(
        "[globe 22] radius {:.0} km, water {:.3e} km3, continental crust {:.3e} km3, ridge crust {:.2} km, spreading {:.1} mm/yr (Earth {:.1}), law S {:.2} km2/yr",
        g.facts.radius_m * 1e-3,
        g.facts.water_m3 * 1e-9,
        g.facts.cont_m3 * 1e-9,
        g.facts.tect[EPOCHS - 1].crust_km,
        g.facts.tect[EPOCHS - 1].full_rate_mm_yr,
        g.facts.earth_rate,
        g.facts.tect[EPOCHS - 1].area_km2_yr
    );
    print_rows("22", &g);
    print_ages("22", &g, g.rows.last().unwrap().made_km2_yr);
}


/// Two plates sliding past each other along a whole great circle (a transform, 40,030 km at 50 mm/yr), the circle
/// along the cube's equator and oblique to it: no floor is made and none taken (before `HEAD_ON` the oblique one made
/// 0.42 km2/yr at n = 32, a quarter of a ridge's).
#[test]
fn a_transform_makes_and_takes_no_floor() {
    for (n, pole) in [(32usize, [0.0, 0.0, 1.0]), (32, norm([0.3, 0.5, 0.8])), (48, norm([0.3, 0.5, 0.8]))] {
        let mut g = Globe::start(7, n, Facts::earth());
        g.driven = false;
        g.initiating = false;
        for q in g.parcels.iter_mut() {
            q.plate = if dot(q.p, pole) >= 0.0 { 0 } else { 1 };
            q.kind = Kind::Ocean;
            q.cont_m3 = 0;
        }
        g.plates.truncate(2);
        g.plates[0] = Plate { seed_at: pole, pole, omega: 50.0e3 / g.facts.radius_m };
        g.plates[1] = Plate { seed_at: pole, pole, omega: 0.0 };
        g.raster();
        let n0 = g.parcels.len();
        let dt = 0.25 * g.grid.spacing() * g.facts.radius_m / 50.0e3;
        let steps = (20.0 / dt) as usize;
        for _ in 0..steps {
            g.step(dt);
        }
        println!("[globe transform] n = {n}, pole {pole:.2?}: {steps} steps, parcels {n0} -> {}, made {:.0} m2, taken {:.0} m2", g.parcels.len(), g.made_m2, g.ledger.area_down_m2);
        assert_eq!(g.made_m2, 0.0, "a transform makes no floor");
        assert_eq!(g.ledger.area_down_m2, 0.0, "a transform takes no floor");
    }
}

/// A hemisphere turning about an axis in its own edge opens a ridge along half the edge and closes a trench along the
/// other half, the speed across both going as the sine of the distance from the axis: the floor made and the floor
/// taken are each 2 omega R^2 a Myr, and the trench the ledger measures (each parcel taken standing for its area over
/// its closing speed) is half the great circle, pi R.
#[test]
fn a_hinge_makes_and_takes_what_its_motion_says() {
    for (n, edge) in [(32usize, norm([0.3, 0.5, 0.8])), (48, norm([-0.6, 0.2, 0.3]))] {
        let mut g = Globe::start(7, n, Facts::earth());
        g.driven = false;
        g.initiating = false;
        for q in g.parcels.iter_mut() {
            q.plate = if dot(q.p, edge) >= 0.0 { 0 } else { 1 };
            q.kind = Kind::Ocean;
            q.cont_m3 = 0;
        }
        // an axis in the edge's plane
        let axis = norm(cross(edge, [0.0, 0.0, 1.0]));
        let r = g.facts.radius_m;
        let omega = 50.0e3 / r;
        g.plates.truncate(2);
        g.plates[0] = Plate { seed_at: edge, pole: axis, omega };
        g.plates[1] = Plate { seed_at: edge, pole: axis, omega: 0.0 };
        g.raster();
        let dt = 0.25 * g.grid.spacing() * r / 50.0e3;
        let steps = (20.0 / dt).round() as usize;
        for _ in 0..steps {
            g.step(dt);
        }
        let t = steps as f64 * dt;
        let want = 2.0 * omega * r * r * t;
        let made = g.made_m2 / want;
        let taken = g.ledger.area_down_m2 / want;
        let trench = g.ledger.trench_km_myr / t / (std::f64::consts::PI * r * 1.0e-3);
        println!("[globe hinge] n = {n}: {t:.1} Myr, made {made:.3} and taken {taken:.3} of 2 omega R^2 t, trench {trench:.3} of pi R");
        assert!((made - 1.0).abs() < 0.2 && (taken - 1.0).abs() < 0.2, "floor made {made:.3} and taken {taken:.3} of what the motion opens and closes");
        assert!((trench - 1.0).abs() < 0.25, "the trench measured {trench:.3} of its length");
    }
}

/// Version 6: a continent torn apart where two plates part head-on stretches at its margins before floor is made between
/// them: the first new cell against each side is continent, sharing its donor's crust at one thickness (T&S 2.8: the
/// stretched crust's thickness times beta is the crust it came from), the book stays exact, and farther out the opening
/// makes sea floor. The stretched lithosphere's heat lifts the margin by T&S 4.232's 2,845 m x (1 - 1/beta) at first and
/// by nothing once it has cooled (beta 2: 230 Myr).
#[test]
fn a_continent_torn_apart_stretches_its_margins() {
    let c = 150.0e3 * 3.0e-5 * 1300.0 / (1.16 * std::f64::consts::PI.sqrt());
    assert!((rift_uplift_m(2.0, 0.0) - c * 0.5).abs() < 1e-6, "uplift at rifting {}", rift_uplift_m(2.0, 0.0));
    assert!(rift_uplift_m(2.0, 50.0) < rift_uplift_m(2.0, 10.0) && rift_uplift_m(2.0, 10.0) < rift_uplift_m(2.0, 0.0));
    assert_eq!(rift_uplift_m(2.0, 231.0), 0.0);
    assert_eq!(rift_uplift_m(1.0, 0.0), 0.0);
    // GLOBE LAND v13: T&S 4.232's coefficient is 2.32 squared (eq. 4.126, yL = 2.32 sqrt(kappa t)): the lithosphere is back
    // at its first thickness when 1/beta^2 + 2.32^2 kappa t / yL0^2 = 1 (beta 2: 99 Myr, not the 230 of 2.322), and the book's
    // Fig. 4.53 thermal fall at beta 2 (150 km lithosphere, 50 Myr) is the formula's with 2.32^2: 8.45 km read, 8.50 computed
    let t_done = |beta: f64| (1.0 - 1.0 / (beta * beta)) * 150.0e3 * 150.0e3 / (2.32 * 2.32 * 1.0e-6) / (1.0e6 * 3.15576e7);
    assert!((t_done(2.0) - 99.0).abs() < 1.0, "beta 2 done at {} Myr", t_done(2.0));
    assert!(rift_uplift_m(2.0, t_done(2.0) - 2.0) > 0.0 && rift_uplift_m(2.0, t_done(2.0) + 2.0) == 0.0);
    assert!(rift_uplift_m(2.0, 50.0) < 0.5 * rift_uplift_m(2.0, 0.0), "uplift left at 50 Myr {}", rift_uplift_m(2.0, 50.0));
    for (n, edge) in [(32usize, norm([0.3, 0.5, 0.8])), (48, norm([-0.6, 0.2, 0.3]))] {
        // GLOBE LAND v18: the claim is the plain rift's (new stretched cells at beta 1.5-2.6); the flipped default stretches its margins across
        // the rift zone instead (`rift_zone`, tested below), so the fixture is the world as it was
        let mut g = Globe::start_with(7, n, Facts::earth(), Land::off());
        g.driven = false;
        g.initiating = false;
        let axis = norm(cross(edge, [0.0, 0.0, 1.0]));
        let r = g.facts.radius_m;
        let omega = 50.0e3 / r;
        // the middle of the half of the edge that opens, and a continent 1,500 km round it astride the edge
        let m0 = norm(cross(axis, edge));
        let m = if dot(cross(axis, m0), edge) > 0.0 { m0 } else { [-m0[0], -m0[1], -m0[2]] };
        let h0 = 40_000.0;
        for q in g.parcels.iter_mut() {
            q.plate = if dot(q.p, edge) >= 0.0 { 0 } else { 1 };
            let cont = angle(q.p, m) * r < 1.5e6;
            q.kind = if cont { Kind::Continent } else { Kind::Ocean };
            q.cont_m3 = if cont { (h0 * q.area_m2).round() as i64 } else { 0 };
            q.arc_m3 = 0;
        }
        g.book0 = g.book();
        g.plates.truncate(2);
        g.plates[0] = Plate { seed_at: edge, pole: axis, omega };
        g.plates[1] = Plate { seed_at: edge, pole: axis, omega: 0.0 };
        g.raster();
        let dt = 0.25 * g.grid.spacing() * r / 50.0e3;
        for _ in 0..(20.0 / dt).round() as usize {
            g.step(dt);
            assert_eq!(g.book(), g.book0, "the continental book");
        }
        let stretched: Vec<&Parcel> = g.parcels.iter().filter(|q| q.beta > 1.0).collect();
        let made: Vec<&Parcel> = stretched.iter().copied().filter(|q| q.born > -1e9 && q.id as usize >= g.grid.centre.len()).collect();
        // a stretched parcel's crust times beta is the crust its donor had when it was stretched: the first 40 km less
        // what the land wore off it before (erosion only takes)
        let ratio: Vec<f64> = stretched.iter().map(|q| q.thick_m() * q.beta / h0).collect();
        let (lo, hi) = (ratio.iter().cloned().fold(f64::MAX, f64::min), ratio.iter().cloned().fold(0.0, f64::max));
        let betas: Vec<f64> = made.iter().map(|q| q.beta).collect();
        println!("[globe stretch] n = {n}: {} stretched parcels ({} new), betas {:.2?}, h beta / h0 {lo:.4}-{hi:.4}, floor made {:.3e} km2, margin made {:.3e} km2", stretched.len(), made.len(), betas, g.made_m2 * 1e-6, g.ledger.stretched_m2 * 1e-6);
        assert!(made.len() >= 2, "the torn continent made stretched margins ({})", made.len());
        assert!(made.iter().all(|q| q.kind == Kind::Continent && q.beta > 1.5 && q.beta < 2.6), "a new margin cell's beta: {betas:.2?}");
        assert!(hi < 1.0 + 1e-4 && lo > 0.95, "a stretched parcel's crust times beta is its donor's crust: {lo:.4}-{hi:.4} of the first");
        assert!(g.made_m2 > 0.0, "farther out the opening makes sea floor");
    }
}

/// A PNG of 8-bit RGB rows (stored deflate blocks: no compression crate needed).
fn write_png(path: &std::path::Path, w: usize, h: usize, rgb: &[u8]) {
    fn crc(data: &[u8]) -> u32 {
        let mut c = 0xffff_ffffu32;
        for &b in data {
            c ^= u32::from(b);
            for _ in 0..8 {
                c = if c & 1 != 0 { 0xedb8_8320 ^ (c >> 1) } else { c >> 1 };
            }
        }
        !c
    }
    fn chunk(out: &mut Vec<u8>, kind: &[u8], data: &[u8]) {
        out.extend_from_slice(&(data.len() as u32).to_be_bytes());
        let mut k = kind.to_vec();
        k.extend_from_slice(data);
        out.extend_from_slice(&k);
        out.extend_from_slice(&crc(&k).to_be_bytes());
    }
    let mut raw = Vec::with_capacity(h * (3 * w + 1));
    for y in 0..h {
        raw.push(0);
        raw.extend_from_slice(&rgb[y * 3 * w..(y + 1) * 3 * w]);
    }
    let mut z = vec![0x78, 0x01];
    for (i, block) in raw.chunks(65_535).enumerate() {
        let last = (i + 1) * 65_535 >= raw.len();
        z.push(u8::from(last));
        z.extend_from_slice(&(block.len() as u16).to_le_bytes());
        z.extend_from_slice(&(!(block.len() as u16)).to_le_bytes());
        z.extend_from_slice(block);
    }
    let (mut a, mut b) = (1u32, 0u32);
    for &x in &raw {
        a = (a + u32::from(x)) % 65_521;
        b = (b + a) % 65_521;
    }
    z.extend_from_slice(&((b << 16) | a).to_be_bytes());
    let mut out = b"\x89PNG\r\n\x1a\n".to_vec();
    let mut ihdr = Vec::new();
    ihdr.extend_from_slice(&(w as u32).to_be_bytes());
    ihdr.extend_from_slice(&(h as u32).to_be_bytes());
    ihdr.extend_from_slice(&[8, 2, 0, 0, 0]);
    chunk(&mut out, b"IHDR", &ihdr);
    chunk(&mut out, b"IDAT", &z);
    chunk(&mut out, b"IEND", &[]);
    std::fs::write(path, out).expect("write png");
}

/// A ramp of tonal colours (no stark white): t in 0..1.
fn ramp(t: f64, stops: &[[f64; 3]]) -> [u8; 3] {
    let t = t.clamp(0.0, 1.0) * (stops.len() - 1) as f64;
    let i = (t.floor() as usize).min(stops.len() - 2);
    let f = t - i as f64;
    std::array::from_fn(|k| (stops[i][k] * (1.0 - f) + stops[i + 1][k] * f) as u8)
}

/// The plates now as an equirectangular picture `w` x `w/2`: each plate a muted hue of its own, its continents light
/// and its sea floor dark, so a continent's breakup shows as one light mass going to several plates' hues.
fn plate_picture(g: &Globe, w: usize) -> Vec<u8> {
    let h = w / 2;
    let mut img = vec![0u8; w * h * 3];
    for y in 0..h {
        let lat = std::f64::consts::FRAC_PI_2 - (y as f64 + 0.5) / h as f64 * std::f64::consts::PI;
        for x in 0..w {
            let lon = (x as f64 + 0.5) / w as f64 * std::f64::consts::TAU - std::f64::consts::PI;
            let d = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
            let q = &g.parcels[g.owner[g.grid.cell_of(d)] as usize];
            let hue = (q.plate as f64 * 0.618_034).fract();
            let base = ramp(hue, &[[150.0, 90.0, 80.0], [160.0, 140.0, 80.0], [90.0, 140.0, 100.0], [80.0, 120.0, 150.0], [120.0, 90.0, 140.0], [150.0, 90.0, 80.0]]);
            let pc = if q.kind == Kind::Continent { base.map(|v| (v as f64 * 1.3).min(225.0) as u8) } else { base.map(|v| (v as f64 * 0.42) as u8) };
            let i = (y * w + x) * 3;
            img[i..i + 3].copy_from_slice(&pc);
        }
    }
    img
}

/// Run a globe from its start, keeping a plate picture every 100 Myr (the start's included): eight frames over the
/// spin-up and the realm's epochs, laid out four across.
fn run_with_strip(mut g: Globe, fw: usize) -> (Globe, Vec<u8>, usize, usize) {
    let fh = fw / 2;
    let mut frames: Vec<Vec<u8>> = vec![plate_picture(&g, fw)];
    let mut next = g.now + 100.0;
    g.run_with(|g| {
        if g.now >= next - 1e-6 {
            frames.push(plate_picture(g, fw));
            next += 100.0;
        }
    });
    let cols = 4;
    let rows = frames.len().div_ceil(cols);
    let (w, h) = (cols * fw + (cols - 1) * 4, rows * fh + (rows - 1) * 4);
    let mut strip = vec![24u8; w * h * 3];
    for (k, f) in frames.iter().enumerate() {
        let (ox, oy) = ((k % cols) * (fw + 4), (k / cols) * (fh + 4));
        for y in 0..fh {
            let at = ((oy + y) * w + ox) * 3;
            strip[at..at + fw * 3].copy_from_slice(&f[y * fw * 3..(y + 1) * fw * 3]);
        }
    }
    (g, strip, w, h)
}

/// Diagnostic maps of a globe now (equirectangular, 1024 x 512): the floor's age, the crust's thickness, the crust's
/// make (composition class), the plates; and a strip of the plates every 100 Myr over the run (`*-plates-strip.png`,
/// the start top left). Run by hand: `cargo test --lib world::globe::tests::diagnostic_maps -- --ignored --nocapture`
/// (`GLOBE_MAPS_ONLY=earth-n32,...` runs a subset).
#[test]
#[ignore]
fn diagnostic_maps() {
    let dir = std::path::PathBuf::from(std::env::var("GLOBE_MAPS_DIR").unwrap_or_else(|_| "target/experiments/voxel/planet/globe-v6".to_string()));
    std::fs::create_dir_all(&dir).unwrap();
    let only: Option<Vec<String>> = std::env::var("GLOBE_MAPS_ONLY").ok().map(|v| v.split(',').map(|x| x.trim().to_string()).collect());
    let mut worlds: Vec<(String, Globe)> = Vec::new();
    for (name, seed, n) in [("earth-n32", 3u32, 32usize), ("earth-n64", 3, 64), ("seed22-n32", 22, 32), ("seed22-n64", 22, 64)] {
        if only.as_ref().is_some_and(|o| !o.iter().any(|x| x == name)) {
            continue;
        }
        let facts = if seed == 3 { Facts::earth() } else { Facts::of_seed(seed) };
        let (g, strip, sw, sh) = run_with_strip(Globe::start(seed, n, facts), 512);
        let p = dir.join(format!("{name}-plates-strip.png"));
        write_png(&p, sw, sh, &strip);
        println!("[globe maps] {}", p.display());
        worlds.push((name.to_string(), g));
    }
    let (w, h) = (1024usize, 512usize);
    for (name, g) in &worlds {
        // the run's numbers with its maps
        print_rows(name, g);
        let last = g.rows.last().unwrap();
        print_ages(name, g, last.made_km2_yr);
        let qs = g.age_quantiles(&[0.5, 0.9, 0.99]);
        let sed: f64 = g.parcels.iter().map(|q| q.sed_m3 as f64).sum::<f64>() * 1e-9;
        println!("[globe {name}] now: land {:.3}, ocean {:.0} m, land height {:.0} m, oldest {:.0} Myr, median {:.0}, 90% {:.0}, 99% {:.0}, continental crust {:.3e} km3 (start {:.3e}) + sediment {:.3e} km3, {} plates", last.land_share, last.mean_ocean_depth_m, last.mean_land_m, last.oldest_floor_myr, qs[0], qs[1], qs[2], last.cont_km3, g.facts.cont_m3 * 1e-9, sed, last.plates);
        let cols: Vec<Column> = (0..g.grid.centre.len()).map(|c| g.column(c)).collect();
        let (mut age, mut thick, mut make) = (vec![0u8; w * h * 3], vec![0u8; w * h * 3], vec![0u8; w * h * 3]);
        // version 6: the ground a player sees, from the heights the planet reads (`Globe::height_at`) and each cell's margin
        let heights = g.heights();
        let margins = g.margins_of(&heights);
        let hash = Hash::of(&g.grid.centre, 2.0 * g.grid.spacing());
        let mut relief = vec![0u8; w * h * 3];
        let plate = plate_picture(g, w);
        let mut counts = [0usize; 6];
        for y in 0..h {
            let lat = std::f64::consts::FRAC_PI_2 - (y as f64 + 0.5) / h as f64 * std::f64::consts::PI;
            for x in 0..w {
                let lon = (x as f64 + 0.5) / w as f64 * std::f64::consts::TAU - std::f64::consts::PI;
                let d = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
                let col = &cols[g.grid.cell_of(d)];
                let i = (y * w + x) * 3;
                // AGE: sea floor 0 (warm) .. 200+ Myr (deep blue-violet); continents a flat grey-brown
                let a = if col.kind == Kind::Ocean {
                    ramp(col.age_myr / 200.0, &[[214.0, 120.0, 84.0], [200.0, 186.0, 104.0], [96.0, 160.0, 132.0], [70.0, 110.0, 168.0], [64.0, 56.0, 120.0], [30.0, 24.0, 48.0]])
                } else {
                    [118, 108, 96]
                };
                // THICKNESS: the crust (arc + floor or continent), 0..70 km
                let km = (col.crust_m + col.floor_m) / 1000.0;
                let t = ramp(km / 70.0, &[[24.0, 30.0, 52.0], [52.0, 92.0, 120.0], [120.0, 160.0, 110.0], [210.0, 180.0, 100.0], [196.0, 96.0, 70.0]]);
                // MAKE: 0 floor (MORB), 1 floor with arc crust, 2 first continents, 3 arc-made continent (> half),
                // 4 any with over 2 km of sediment (darker)
                // (version 6) 5: a stretched margin (continental crust with beta > 1), teal grey
                let class = match col.kind {
                    Kind::Ocean if col.crust_m > 1.0 => 1,
                    Kind::Ocean => 0,
                    Kind::Continent if col.beta > 1.0 => 5,
                    Kind::Continent if col.crust_arc_share > 0.5 => 3,
                    Kind::Continent => 2,
                };
                let mut m = [[58.0, 96.0, 140.0], [200.0, 128.0, 70.0], [150.0, 140.0, 124.0], [176.0, 76.0, 72.0], [0.0; 3], [104.0, 150.0, 146.0]][class];
                if col.sed_m > 2000.0 {
                    m = m.map(|v| v * 0.6);
                    counts[4] += 1;
                }
                counts[class] += 1;
                // RELIEF: land by height (0..5 km, green to brown to grey), shelf pale (to the 140 m break), slope and rise
                // mid blue, the deep floor darkening to 6 km
                let z = g.height_at(&heights, &hash, d);
                let rl = match margins[g.grid.cell_of(d)] {
                    _ if z >= 0.0 => ramp(z / 5000.0, &[[86.0, 140.0, 84.0], [170.0, 168.0, 104.0], [150.0, 112.0, 80.0], [200.0, 196.0, 190.0]]),
                    Margin::Shelf | Margin::Land => ramp(-z / SHELF_BREAK_M, &[[168.0, 214.0, 214.0], [120.0, 186.0, 200.0]]),
                    Margin::Slope => ramp(-z / 4000.0, &[[96.0, 150.0, 190.0], [52.0, 92.0, 150.0]]),
                    Margin::Deep => ramp((-z - 2500.0) / 3500.0, &[[44.0, 80.0, 138.0], [16.0, 30.0, 70.0]]),
                };
                relief[i..i + 3].copy_from_slice(&rl);
                age[i..i + 3].copy_from_slice(&a);
                thick[i..i + 3].copy_from_slice(&t);
                make[i..i + 3].copy_from_slice(&m.map(|v| v as u8));
            }
        }
        for (kind, img) in [("relief", &relief), ("age", &age), ("crust-thickness", &thick), ("composition", &make), ("plates", &plate)] {
            let p = dir.join(format!("{name}-{kind}.png"));
            write_png(&p, w, h, img);
            println!("[globe maps] {}", p.display());
        }
        let n = (w * h) as f64;
        println!("[globe maps] {name}: pixels floor {:.3}, floor with arc crust {:.3}, first continents {:.3}, arc-made continent {:.3}, stretched margin {:.3}, over 2 km of sediment {:.3}", counts[0] as f64 / n, counts[1] as f64 / n, counts[2] as f64 / n, counts[3] as f64 / n, counts[5] as f64 / n, counts[4] as f64 / n);
    }
}

/// A cell and its neighbours can cross the shelf break through support and flexure alone.
/// Point queries used for rock samples must see the same coasts as the full height field.
#[test]
fn columns_follow_the_supported_and_flexed_shelf() {
    let mut g = Globe::start(5, 16, Facts::of_seed(5));
    let n = g.owner.len();
    g.sea_m = 0.0;
    g.flex_m.clear();
    g.support_m.clear();
    // Put the floor well below the break, then raise a shelf at a face corner.
    g.support_m = g.dries().into_iter().map(|dry| -1000.0 - dry).collect();
    g.support_m[0] += 950.0;
    g.flex_m = vec![0.0; n];
    let neighbour = g.grid.near[0][0] as usize;
    for (lift, centre, adjacent) in [
        (0.0, Margin::Shelf, Margin::Slope),
        (100.0, Margin::Land, Margin::Slope),
        (-500.0, Margin::Deep, Margin::Deep),
    ] {
        g.flex_m[0] = lift;
        let margins = g.margins_of(&g.heights());
        assert_eq!(margins[0], centre);
        assert_eq!(margins[neighbour], adjacent);
        for (i, expected) in margins.into_iter().enumerate() {
            assert_eq!(g.column(i).margin, expected, "cell {i}, lift {lift}");
        }
    }
}

/// A run is the same on one thread and on twelve, byte for byte, and its bake reads back to the same globe.
#[test]
fn any_thread_count_runs_the_same_globe_and_the_bake_reads_back() {
    // small passes split too, so twelve threads each take a share of n = 16's 1,536 cells
    set_min_per_thread(64);
    let run = |th: usize| {
        set_threads(th);
        let mut g = Globe::start(5, 16, Facts::of_seed(5));
        g.run();
        g
    };
    let t = std::time::Instant::now();
    let a = run(1);
    let ta = t.elapsed().as_secs_f64();
    let t = std::time::Instant::now();
    let b = run(12);
    let tb = t.elapsed().as_secs_f64();
    set_threads(0);
    set_min_per_thread(0);
    let (ba, bb) = (a.to_bytes(), b.to_bytes());
    println!("[globe threads] seed 5, n = 16: 1 thread {ta:.1} s, 12 threads {tb:.1} s; bake {} bytes", ba.len());
    assert!(ba == bb, "one thread and twelve made different globes");
    let c = Globe::from_bytes(&ba, Facts::of_seed(5)).expect("the bake reads back");
    assert!(c.to_bytes() == ba, "the bake read back writes the same bytes");
    assert_eq!(c.rows.len(), a.rows.len());
    assert_eq!(c.book(), a.book());
    assert_eq!(c.heights(), a.heights());
    for k in [0usize, 7, 100, c.grid.centre.len() - 1] {
        assert_eq!(c.column(k), a.column(k));
    }
    // a bake of other facts does not read back as these
    let mut other = Facts::of_seed(5);
    other.radius_m *= 1.01;
    assert!(Globe::from_bytes(&ba, other).is_none(), "a bake of other facts read back");
}

/// The bake's cost: seed 22 run on `GLOBE_BAKE_THREADS` threads (default 12) at each n of `GLOBE_BAKE_N` (default
/// "64,128"), kept in `BAKE_DIR`, then read back. Slow; run by hand:
/// `GLOBE_BAKE_N=32,64,128 cargo test --lib world::globe::tests::bake_timings -- --ignored --nocapture`.
#[test]
#[ignore]
fn bake_timings() {
    let list = |k: &str, d: &str| -> Vec<usize> { std::env::var(k).unwrap_or_else(|_| d.to_string()).split(',').filter_map(|x| x.trim().parse().ok()).collect() };
    for th in list("GLOBE_BAKE_THREADS", "12") {
        set_threads(th);
        for n in list("GLOBE_BAKE_N", "64,128") {
            let path = Globe::cache_path(22, n, &Facts::of_seed(22));
            let _ = std::fs::remove_file(&path);
            let t = std::time::Instant::now();
            let g = Globe::of_seed(22, n);
            let run = t.elapsed().as_secs_f64();
            let t = std::time::Instant::now();
            let h = Globe::of_seed(22, n);
            let read = t.elapsed().as_secs_f64();
            let size = std::fs::metadata(&path).map(|m| m.len()).unwrap_or(0);
            let r = g.rows.last().unwrap();
            println!("[globe bake] seed 22 n = {n}: run {run:.1} s on {th} threads, read back {read:.2} s, {size} bytes at {}; oldest floor {:.0} Myr, median {:.0}, made {:.2} km2/yr, land {:.3}, continent {:.3e} km3", path.display(), r.oldest_floor_myr, r.median_floor_myr, r.made_km2_yr, r.land_share, r.cont_km3);
            assert!(h.to_bytes() == g.to_bytes());
        }
    }
    set_threads(0);
}

/// GLOBE LAND (12-03): the plain globe's land budget, dumped for the analysis in target/planet-cache/globeland. Every epoch's end:
/// per cell its kind, floor age, crusts, sediment, stretching, dry height and height against the sea. Seeds from
/// `LAND_SEEDS` ("e3" = Earth's facts seed 3, "s22" = the seed's own world), `LAND_N` cells a face edge, out to
/// `LAND_DIR`. A diagnostic: it asserts nothing.
#[test]
#[ignore]
fn land_budget_dump() {
    use std::io::Write;
    let n: usize = std::env::var("LAND_N").ok().and_then(|s| s.parse().ok()).unwrap_or(64);
    let dir = std::path::PathBuf::from(std::env::var("LAND_DIR").unwrap_or_else(|_| "target/planet-cache/globeland/runs".to_string()));
    let _ = std::fs::create_dir_all(&dir);
    let seeds = std::env::var("LAND_SEEDS").unwrap_or_else(|_| "e3".to_string());
    for s in seeds.split(',') {
        let (earth, seed) = (s.starts_with('e'), s[1..].parse::<u32>().unwrap());
        let facts = if earth { Facts::earth() } else { Facts::of_seed(seed) };
        let tag = format!("{s}-n{n}");
        let mut g = Globe::start(seed, n, facts).with_land(Land::from_env());
        // GLOBE LAND v4: the diagnostics' counters (not read by the run) and a census per epoch beside the dump
        g.trace.on = true;
        let mut cen = std::io::BufWriter::new(std::fs::File::create(dir.join(format!("{tag}-census.txt"))).unwrap());
        // GLOBE LAND v5: every plate at each epoch's end (`plate_census`)
        let mut pls = std::io::BufWriter::new(std::fs::File::create(dir.join(format!("{tag}-plates.txt"))).unwrap());
        let mut last = (g.ledger, g.trace.clone(), g.now, g.foundered_m3);
        let t0 = std::time::Instant::now();
        let path = dir.join(format!("{tag}.csv"));
        let mut f = std::io::BufWriter::new(std::fs::File::create(&path).unwrap());
        writeln!(f, "epoch,time,sea_m,cell,lat,lon,area_m2,kind,age,floor_m,cont_m,arc_m,sed_m,beta,str_age,dry_m,h_m,support_m,heat_age,hcell_m,pid,plate,cover_m2,conv_d,div_d,rc_m,rs_m,cfrac").unwrap();
        let r2 = g.facts.radius_m * g.facts.radius_m;
        let total_area_m2 = g.grid.sr.iter().sum::<f64>() * r2;
        let mut e = 0usize;
        // GLOBE LAND v13 (diagnostic): `LAND_DUMP_FROM` (Myr, negative) starts the dump inside the spin-up; unset, the dump is the run's 24 epochs
        let from: f64 = std::env::var("LAND_DUMP_FROM").ok().and_then(|s| s.parse().ok()).unwrap_or(-(EPOCHS as f64) * EPOCH_MYR);
        g.run_with(|g| {
            let k = (g.now / EPOCH_MYR).round();
            if (g.now - k * EPOCH_MYR).abs() > 1e-6 || g.now < from + 1e-6 {
                return;
            }
            e += 1;
            let h = g.heights();
            // GLOBE LAND v6: the surface as the sea stands on it, and each cell's mean over it
            let (sub, hcell) = g.surface();
            {
                let tc = g.trench_census();
                let (l0, t0r, now0) = (&last.0, &last.1, last.2);
                let span = (g.now - now0).max(1e-9);
                let total: f64 = g.grid.sr.iter().sum::<f64>() * r2;
                let km3 = |v: i128| v as f64 * 1.0e-9 / (span * 1.0e6);
                let f = |v: &[f64; 5]| v.iter().map(|x| format!("{x:.0}")).collect::<Vec<_>>().join(" ");
                let dv: Vec<f64> = (0..5).map(|i| g.trace.down_by_v_m2[i] - t0r.down_by_v_m2[i]).collect();
                let dt: Vec<f64> = (0..5).map(|i| g.trace.down_thin_by_v_m2[i] - t0r.down_thin_by_v_m2[i]).collect();
                let cell = total / g.grid.sr.len() as f64;
                let _ = writeln!(
                    cen,
                    "e {e} t {:.0} plates {} hot {:.4} founder {:.4} cont_raster {:.4} cont_parcels {:.4} | line ocean {} | line cont {} | line thin {} | down_v {} | down_thin_v {} | area: stretched {:.5} promoted {:.5} closed {:.5} joined {:.5} margins {:.5} retreat {:.5} | km3/yr arc {:.3} forearc {:.3} sed_down {:.3} acc {:.3} wedge {:.3} margins {:.3} worn {:.3} | down km2/yr {:.3} erosive {:.4} planed {:.3} | line live {} | sub land {:.4} b200 {:.4} b100 {:.4} mid {:.4} | slabs {} scale {:.4}",
                    g.now,
                    g.plates.len(),
                    {
                        // the continental area whose lithosphere holds over half its last event's heat
                        let (mut hot, mut all) = (0.0, 0.0);
                        for c in 0..g.owner.len() {
                            let q = &g.parcels[g.owner[c] as usize];
                            if q.kind != Kind::Continent {
                                continue;
                            }
                            all += g.grid.sr[c];
                            let age = g.heat_at.get(&q.id).or_else(|| g.hot.get(&q.id)).map(|&t| g.now - t);
                            let f = age.map(|a| if g.land.thermal { thermal_share(a) } else { (-a / backarc_tau_myr()).exp() }).unwrap_or(0.0);
                            if f > 0.5 {
                                hot += g.grid.sr[c];
                            }
                        }
                        hot / all.max(1e-30)
                    },
                    km3(g.foundered_m3 - last.3),
                    (0..g.owner.len()).filter(|&c| g.parcels[g.owner[c] as usize].kind == Kind::Continent).map(|c| g.grid.sr[c] * r2).sum::<f64>() / total,
                    g.parcels.iter().filter(|q| q.kind == Kind::Continent).map(|q| q.area_m2).sum::<f64>() / total,
                    f(&tc.ocean_km),
                    f(&tc.cont_km),
                    f(&tc.thin_km),
                    dv.iter().map(|x| format!("{:.4}", x / (span * 1.0e12))).collect::<Vec<_>>().join(" "),
                    dt.iter().map(|x| format!("{:.4}", x / (span * 1.0e12))).collect::<Vec<_>>().join(" "),
                    (g.ledger.stretched_m2 - l0.stretched_m2) / total,
                    (g.trace.promoted - t0r.promoted) as f64 * cell / total,
                    (g.ledger.closed_m2 - l0.closed_m2) / total,
                    (g.trace.joined_m2 - t0r.joined_m2) / total,
                    (g.ledger.margin_m2 - l0.margin_m2) / total,
                    (g.ledger.retreat_m2 - l0.retreat_m2) / total,
                    km3(g.ledger.arc_m3 - l0.arc_m3),
                    km3(g.ledger.forearc_m3 - l0.forearc_m3),
                    km3(g.ledger.sed_down_m3 - l0.sed_down_m3),
                    km3(g.ledger.accreted_m3 - l0.accreted_m3),
                    km3(g.ledger.wedge_down_m3 - l0.wedge_down_m3),
                    km3(g.ledger.margin_m3 - l0.margin_m3),
                    km3(g.ledger.worn_m3 - l0.worn_m3),
                    (g.ledger.area_down_m2 - l0.area_down_m2) / (span * 1.0e12),
                    (g.ledger.erosive_m2 - l0.erosive_m2) / (g.ledger.area_down_m2 - l0.area_down_m2).max(1.0),
                    km3(g.ledger.planed_m3 - l0.planed_m3),
                    // GLOBE LAND v6: the trench line whose slab reached the arc's depth, the surface's bands as the sea
                    // stands on it (the margins' tapers with `Land::margin_taper`), the slabs kept
                    f(&tc.live_km),
                    sub.iter().filter(|x| x.0 >= 0.0).map(|x| x.1).sum::<f64>() / total,
                    sub.iter().filter(|x| x.0 >= -200.0 && x.0 < 0.0).map(|x| x.1).sum::<f64>() / total,
                    sub.iter().filter(|x| x.0 >= -100.0 && x.0 < 100.0).map(|x| x.1).sum::<f64>() / total,
                    sub.iter().filter(|x| x.0 >= -3000.0 && x.0 < -200.0).map(|x| x.1).sum::<f64>() / total,
                    g.slab.len(),
                    g.speed_scale
                );
                // GLOBE LAND v7 (diagnostics): parcels owning no cell and owning two or more, continental / oceanic
                {
                    let mut cnt = vec![0u32; g.parcels.len()];
                    for &k in &g.owner {
                        cnt[k as usize] += 1;
                    }
                    let tally = |kind: Kind, f: &dyn Fn(u32) -> bool| g.parcels.iter().zip(&cnt).filter(|(q, n)| q.kind == kind && f(**n)).count();
                    let _ = writeln!(
                        cen,
                        "cover e {e} orphans {} {} multi {} {}",
                        tally(Kind::Continent, &|n| n == 0),
                        tally(Kind::Ocean, &|n| n == 0),
                        tally(Kind::Continent, &|n| n >= 2),
                        tally(Kind::Ocean, &|n| n >= 2)
                    );
                    // GLOBE LAND v8 (diagnostics): where the load was laid and whose sediment went down, km3/yr
                    let tk = |a: f64, b: f64| (a - b) * 1.0e-9 / (span * 1.0e6);
                    let _ = writeln!(
                        cen,
                        "sed e {e} laid_cont {:.4} laid_ocean {:.4} laid_edge {:.4} laid_end {:.4} rained {:.4} down_cont {:.4} down_ocean {:.4} worn {:.4}",
                        tk(g.trace.laid_cont_m3, t0r.laid_cont_m3),
                        tk(g.trace.laid_ocean_m3, t0r.laid_ocean_m3),
                        tk(g.trace.laid_edge_m3, t0r.laid_edge_m3),
                        tk(g.trace.laid_end_m3, t0r.laid_end_m3),
                        km3(g.ledger.rained_m3 - l0.rained_m3),
                        tk(g.trace.down_cont_sed_m3, t0r.down_cont_sed_m3),
                        tk(g.trace.down_ocean_sed_m3, t0r.down_ocean_sed_m3),
                        km3(g.ledger.worn_m3 - l0.worn_m3)
                    );
                    // GLOBE LAND v14 (diagnostics): crust collapsed, the graded plain's share of the worn load, stretched margins
                    // taken down under sea floor and under a continent (km2 per epoch), km3/yr
                    let _ = writeln!(
                        cen,
                        "v14 e {e} collapsed {:.4} laid_graded {:.4} margin_under_ocean_km2 {:.0} margin_under_cont_km2 {:.0} margin_km3yr {:.4}",
                        tk(g.trace.collapsed_m3, t0r.collapsed_m3),
                        tk(g.trace.laid_graded_m3, t0r.laid_graded_m3),
                        (g.trace.margin_under_ocean_m2 - t0r.margin_under_ocean_m2) / 1.0e6,
                        (g.trace.margin_under_cont_m2 - t0r.margin_under_cont_m2) / 1.0e6,
                        km3(g.ledger.margin_m3 - l0.margin_m3)
                    );
                    // GLOBE LAND v15 (diagnostics, the load trace): worn off sediment and off crust, the plain's deposits by distance from
                    // the mouth (under 100, 100-300, 300-1,000, 1,000-2,000, over 2,000 km), the load that reached the coast, km3/yr
                    {
                        let gk = |i: usize| tk(g.trace.graded_by_km[i], t0r.graded_by_km[i]);
                        let _ = writeln!(
                            cen,
                            "v15 e {e} wear_sed {:.4} wear_crust {:.4} graded_km {:.4} {:.4} {:.4} {:.4} {:.4} coast_load {:.4} planed {:.4}",
                            tk(g.trace.wear_sed_m3, t0r.wear_sed_m3),
                            tk(g.trace.wear_crust_m3, t0r.wear_crust_m3),
                            gk(0), gk(1), gk(2), gk(3), gk(4),
                            tk(g.trace.coast_load_m3, t0r.coast_load_m3),
                            km3(g.ledger.planed_m3 - l0.planed_m3)
                        );
                    }
                    // GLOBE LAND v19 (diagnostics): the graded plain's cost to the shelf (area shares of the shelf before the deposits, per epoch; the
                    // coastal band's deposits, km3/yr) and the initiations (B1 candidates, by a closing boundary, by a collision, both, started)
                    {
                        let (b, t) = (&g.trace, t0r);
                        let sh = (b.v19_shelf_m2 - t.v19_shelf_m2).max(1.0);
                        let _ = writeln!(
                            cen,
                            "v19 e {e} shelf_flip {:.5} shelf_raised_any {:.5} gp_coastal {:.4} fix_sent {:.4} | init_b1 {} bnd {} col {} both {} started {}",
                            (b.v19_flip_m2 - t.v19_flip_m2) / sh,
                            (b.v19_raise_m2 - t.v19_raise_m2) / sh,
                            tk(b.v19_gp_coastal_m3, t.v19_gp_coastal_m3),
                            tk(b.v19_fix_sent_m3, t.v19_fix_sent_m3),
                            b.v19_init_b1 - t.v19_init_b1,
                            b.v19_init_boundary - t.v19_init_boundary,
                            b.v19_init_collision - t.v19_init_collision,
                            b.v19_init_both - t.v19_init_both,
                            g.ledger.initiations - l0.initiations
                        );
                    }
                    // GLOBE LAND v16 (diagnostics, the area balance): plate taken down under a continental / an oceanic overriding parcel (km2/yr),
                    // forearc crust off each kind (km3/yr), the crust `Land::trench_loss` sent down (km3/yr), the continental crust's volume
                    // (1e6 km3) and the share of the globe the continental parcels cover
                    {
                        let dk = |x: f64, y: f64| (x - y) / (span * 1.0e12);
                        let _ = writeln!(
                            cen,
                            "v16 e {e} down_cont {:.4} down_ocean {:.4} fore_cont {:.4} fore_other {:.4} loss {:.4} cont_vol {:.4} share {:.4} eaten_all {:.5} eaten_live {:.5} founder_km3yr {:.3} closed_front {:.5} closed_patch {:.5} closed_ring {:.5} joined {:.5}",
                            dk(g.trace.v16_down_cont_m2, t0r.v16_down_cont_m2),
                            dk(g.trace.v16_down_ocean_m2, t0r.v16_down_ocean_m2),
                            tk(g.trace.v16_fore_cont_m3, t0r.v16_fore_cont_m3),
                            tk(g.trace.v16_fore_other_m3, t0r.v16_fore_other_m3),
                            tk(g.trace.v16_loss_m3, t0r.v16_loss_m3),
                            g.rows.last().map(|r| r.cont_km3).unwrap_or(0.0) * 1.0e-6,
                            g.parcels.iter().filter(|q| q.kind == Kind::Continent).map(|q| q.area_m2).sum::<f64>() / total,
                            g.eaten.values().sum::<f64>() / total,
                            {
                                let live: std::collections::HashSet<u32> = g.parcels.iter().map(|q| q.id).collect();
                                g.eaten.iter().filter(|(k, _)| live.contains(k)).map(|(_, v)| *v).sum::<f64>() / total
                            },
                            km3(g.foundered_m3 - last.3),
                            (g.trace.closed_front_m2 - t0r.closed_front_m2) / total,
                            (g.trace.closed_patch_m2 - t0r.closed_patch_m2) / total,
                            (g.trace.closed_ring_m2 - t0r.closed_ring_m2) / total,
                            (g.trace.joined_m2 - t0r.joined_m2) / total
                        );
                    }
                    // GLOBE LAND v17 (diagnostics): the retreat's book (share of the globe per epoch; stock on live ids and on dead ones),
                    // the continent's cells by class (stretched passive margin, erosive forearc within an epoch, other) and how much of each
                    // is drowned, the shortened seas
                    {
                        let now = g.now;
                        let live: std::collections::HashSet<u32> = g.parcels.iter().map(|q| q.id).collect();
                        let stock_live: f64 = g.eaten.iter().filter(|(k, _)| live.contains(k)).map(|(_, v)| *v).sum();
                        let stock_all: f64 = g.eaten.values().sum();
                        let (mut tot, mut c_str, mut c_ero, mut sub, mut s_str, mut s_ero, mut s_oth) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
                        for c in 0..g.owner.len() {
                            let q = &g.parcels[g.owner[c] as usize];
                            if q.kind != Kind::Continent {
                                continue;
                            }
                            let a = g.grid.sr[c] * r2;
                            let st = q.beta > 1.0;
                            let ero = g.trace.v17_erosive_at.get(&q.id).is_some_and(|&t| now - t <= EPOCH_MYR);
                            tot += a;
                            if ero {
                                c_ero += a;
                            } else if st {
                                c_str += a;
                            }
                            if h[c] < 0.0 {
                                sub += a;
                                if ero {
                                    s_ero += a;
                                } else if st {
                                    s_str += a;
                                } else {
                                    s_oth += a;
                                }
                            }
                        }
                        let (b, t) = (&g.trace, t0r);
                        let _ = writeln!(
                            cen,
                            "v17 e {e} booked {:.5} realised {:.5} moved {:.5} dropped {:.5} stock_live {:.5} stock_dead {:.5} | cont {:.4} cont_stretched {:.4} cont_erosive {:.4} drowned {:.4} drowned_erosive {:.4} drowned_stretched {:.4} drowned_other {:.4} | booked_str {:.5} retreated_str {:.5} | short_sea {:.5} short_moved {:.5} nocoast {:.5} | arc_km3yr {:.3}",
                            (b.v17_booked_m2 - t.v17_booked_m2) / total,
                            (b.v17_realised_m2 - t.v17_realised_m2) / total,
                            (b.v17_moved_m2 - t.v17_moved_m2) / total,
                            (b.v17_dropped_m2 - t.v17_dropped_m2) / total,
                            stock_live / total,
                            (stock_all - stock_live) / total,
                            tot / total,
                            c_str / total,
                            c_ero / total,
                            sub / total,
                            s_ero / total,
                            s_str / total,
                            s_oth / total,
                            (b.v17_booked_stretched_m2 - t.v17_booked_stretched_m2) / total,
                            (b.v17_retreated_stretched_m2 - t.v17_retreated_stretched_m2) / total,
                            (b.v17_short_sea_m2 - t.v17_short_sea_m2) / total,
                            (b.v17_short_moved_m2 - t.v17_short_moved_m2) / total,
                            (b.v17_short_nocoast_m2 - t.v17_short_nocoast_m2) / total,
                            km3(g.ledger.arc_m3 - l0.arc_m3)
                        );
                    }
                    // GLOBE LAND v14 (diagnostics, item 4): the wear law's potential on this globe's land now against the same law on
                    // ETOPO1's own hypsometry (`ETOPO1_TOP_M`), km3/yr, and the land's share and mean height
                    {
                        let rate = AHNERT_PER_MYR * long_term_share() * 1.0e-15;
                        let (mut pot, mut land, mut hsum) = (0.0, 0.0, 0.0);
                        for c in 0..g.owner.len() {
                            if h[c] > 0.0 {
                                pot += rate * wear_relief_m(h[c]) * g.grid.sr[c] * r2;
                                land += g.grid.sr[c] * r2;
                                hsum += h[c] * g.grid.sr[c] * r2;
                            }
                        }
                        let (mut epot, mut eland, mut ehsum) = (0.0, 0.0, 0.0);
                        let t = &ETOPO1_TOP_M;
                        for i in 0..t.len() - 1 {
                            let (x0, x1) = (if i == 0 { 0.0 } else if i == 1 { 0.0005 } else { (i - 1) as f64 * 0.01 }, if i == 0 { 0.0005 } else { i as f64 * 0.01 });
                            let hm = if i == 0 { t[0] } else { 0.5 * (t[i] + t[i + 1]) };
                            let _ = (x0, x1);
                            let (a, b) = if i == 0 { (0.0, 0.0005) } else if i == 1 { (0.0005, 0.01) } else { ((i - 1) as f64 * 0.01 + 0.01 * 0.0, i as f64 * 0.01) };
                            let w = (b - a).max(0.0) * total_area_m2;
                            if hm > 0.0 {
                                epot += rate * wear_relief_m(hm) * w;
                                eland += w;
                                ehsum += hm * w;
                            }
                        }
                        let _ = writeln!(
                            cen,
                            "wear e {e} model_pot_km3yr {:.3} model_land {:.4} model_mean_h {:.0} etopo_pot_km3yr {:.3} etopo_land {:.4} etopo_mean_h {:.0}",
                            pot,
                            land / total_area_m2,
                            hsum / land.max(1.0),
                            epot,
                            eland / total_area_m2,
                            ehsum / eland.max(1.0)
                        );
                    }
                    // GLOBE LAND v9 (diagnostics): the rift law's work this epoch: rifts tried and undone, gap cells
                    // filled (all, at a breakup, stretched into continent, broken up), the plates' heat scale
                    let _ = writeln!(
                        cen,
                        "rift e {e} tried {} undone {} rifts {} gaps {} breakup {} stretched {} broken {} inits {} welds {} merges {}",
                        g.trace.rift_tried - t0r.rift_tried,
                        g.trace.rift_undone - t0r.rift_undone,
                        g.ledger.rifts - l0.rifts,
                        g.trace.gap_cells - t0r.gap_cells,
                        g.trace.gap_breakup - t0r.gap_breakup,
                        g.trace.gap_stretched - t0r.gap_stretched,
                        g.trace.gap_broken - t0r.gap_broken,
                        g.ledger.initiations - l0.initiations,
                        g.ledger.welds - l0.welds,
                        g.trace.merges - t0r.merges
                    );
                    // GLOBE LAND v10 (diagnostics): the plates kept across redraws, the plates (all, holding parcels), and
                    // each slow rift: start, slow phase, breakup, rate
                    let held = {
                        let mut h = vec![false; g.plates.len()];
                        for q in &g.parcels {
                            h[q.plate as usize] = true;
                        }
                        h.iter().filter(|&&x| x).count()
                    };
                    let _ = writeln!(cen, "plates e {e} all {} held {held} kept_total {}", g.plates.len(), g.trace.kept_plates);
                    for (i, x) in g.rifts_slow.iter().enumerate() {
                        let _ = writeln!(cen, "slowrift e {e} {i} t0 {:.1} slow {:.0} broken {:.1} rate {:.2}", x.t0, x.slow_myr, x.broken_at, x.rate_mm_yr);
                    }
                    // GLOBE LAND v9 (diagnostics): the plates' speed budget now and the run's wall time by part
                    let open = g.opening_m2_myr();
                    let ridge = g.ridge_line_km();
                    // GLOBE LAND v10 (diagnostics): the ridge as a line (staircase weighed), its head-on, continental and
                    // fast parts, and the opening it carries
                    let rc = g.ridge_census();
                    let _ = writeln!(
                        cen,
                        "ridge e {e} line_km {:.0} head30_km {:.0} cont_km {:.0} fast_km {:.0} open_km2_yr {:.4} spread_mm_yr {:.2}",
                        rc[0],
                        rc[1],
                        rc[2],
                        rc[3],
                        rc[4],
                        if rc[0] > 0.0 { rc[4] / rc[0] * 1.0e6 } else { 0.0 }
                    );
                    let _ = writeln!(
                        cen,
                        "speed e {e} scale {:.4} open_km2_yr {:.4} ask_km2_yr {:.4} ridge_km {:.0} spread_mm_yr {:.2} rms {:.2} plates {} | prof step {:.1} raster {:.1} remap {:.1} flex {:.1} wear {:.1} drive {:.1}",
                        g.speed_scale,
                        open * 1.0e-12,
                        g.heat_asks_m2_myr() * 1.0e-12,
                        ridge,
                        if ridge > 0.0 { open / (ridge * 1.0e3) * 1.0e-3 } else { 0.0 },
                        g.rms_mm_yr(),
                        g.plates.len(),
                        g.trace.prof_s[0],
                        g.trace.prof_s[1],
                        g.trace.prof_s[2],
                        g.trace.prof_s[3],
                        g.trace.prof_s[4],
                        g.trace.prof_s[5]
                    );
                }
                last = (g.ledger, g.trace.clone(), g.now, g.foundered_m3);
                for (k, pc) in g.plate_census().iter().enumerate() {
                    let _ = writeln!(pls, "{e} {k} {:.6e} {:.6e} {:.2} {:.1} {:.1} {:.1} {:.1} {:.1}", pc.area_m2, pc.cont_m2, pc.rms_mm_yr, pc.edge_km, pc.slab_km, pc.over_km, pc.ridge_km, pc.slab_live_km);
                }
            }
            // GLOBE LAND v7 (diagnostics): each cell's distance in cells to the nearest cell on a closing (convergent) and
            // an opening plate boundary (edge neighbours of another plate, head-on within 45 degrees), capped at 9
            let nc = g.owner.len();
            let plate_of: Vec<u16> = (0..nc).map(|c| g.parcels[g.owner[c] as usize].plate).collect();
            let mut conv_d = vec![9u8; nc];
            let mut div_d = vec![9u8; nc];
            for c in 0..nc {
                for &n in g.grid.near[c].iter().take(4) {
                    let n = n as usize;
                    if plate_of[n] == plate_of[c] {
                        continue;
                    }
                    let (p, qn) = (g.grid.centre[c], g.grid.centre[n]);
                    let (va, vb) = (g.vel(plate_of[c], p), g.vel(plate_of[n], p));
                    let rel = [va[0] - vb[0], va[1] - vb[1], va[2] - vb[2]];
                    let dd = [qn[0] - p[0], qn[1] - p[1], qn[2] - p[2]];
                    let (lr, ld) = ((rel[0] * rel[0] + rel[1] * rel[1] + rel[2] * rel[2]).sqrt(), (dd[0] * dd[0] + dd[1] * dd[1] + dd[2] * dd[2]).sqrt());
                    if lr <= 0.0 || ld <= 0.0 {
                        continue;
                    }
                    let cl = (rel[0] * dd[0] + rel[1] * dd[1] + rel[2] * dd[2]) / ld;
                    if cl >= 0.7071 * lr {
                        conv_d[c] = 0;
                    } else if cl <= -0.7071 * lr {
                        div_d[c] = 0;
                    }
                }
            }
            for dist in [&mut conv_d, &mut div_d] {
                for r in 0..8u8 {
                    let fr: Vec<usize> = (0..nc).filter(|&c| dist[c] == r).collect();
                    for c in fr {
                        for &n in &g.grid.near[c] {
                            if dist[n as usize] > r + 1 {
                                dist[n as usize] = r + 1;
                            }
                        }
                    }
                }
            }
            for c in 0..g.owner.len() {
                let q = &g.parcels[g.owner[c] as usize];
                let (la, lo) = lat_lon(g.grid.centre[c]);
                let sup = if g.support_m.len() == g.owner.len() { g.support_m[c] } else { 0.0 };
                let mix = if g.remap_w.len() == g.owner.len() {
                    g.cell_mix(c)
                } else {
                    (q.cont_m3 as f64 / g.area_of(q), q.sed_m3 as f64 / g.area_of(q), if q.kind == Kind::Continent { 1.0 } else { 0.0 })
                };
                writeln!(
                    f,
                    "{e},{:.3},{:.2},{c},{:.4},{:.4},{:.6e},{},{:.3},{:.1},{:.1},{:.1},{:.2},{:.4},{:.3},{:.2},{:.2},{:.2},{:.2},{:.2},{},{},{:.6e},{},{},{:.1},{:.1},{:.4}",
                    g.now,
                    g.sea_m,
                    la,
                    lo,
                    g.grid.sr[c] * r2,
                    if q.kind == Kind::Continent { 1 } else { 0 },
                    g.now - q.born,
                    q.crust_m,
                    q.thick_m(),
                    q.arc_m3 as f64 / q.area_m2,
                    q.sed_m(),
                    q.beta,
                    if q.stretched_at.is_finite() { g.now - q.stretched_at } else { -1.0 },
                    g.dry_of(q),
                    h[c],
                    sup,
                    // GLOBE LAND v4: Myr since the column's last thermal event (`heat_at`, else v3's `hot`), -1 never
                    g.heat_at.get(&q.id).or_else(|| g.hot.get(&q.id)).map(|&t| g.now - t).unwrap_or(-1.0),
                    hcell[c],
                    q.id,
                    q.plate,
                    g.area_of(q),
                    conv_d[c],
                    div_d[c],
                    // GLOBE LAND v8: the cell's remapped crust and sediment and its continental share (`Land::area_remap`;
                    // without it, the owner's over the area it covers)
                    mix.0,
                    mix.1,
                    mix.2
                )
                .unwrap();
            }
        });
        drop(f);
        drop(cen);
        drop(pls);
        print_rows(&tag, &g);
        let w = std::fs::File::create(dir.join(format!("{tag}-rows.txt")));
        if let Ok(mut w) = w {
            for r in &g.rows {
                let _ = writeln!(w, "{} {:.1} {:.2} {:.4} {:.1} {:.1} {:.1} {:.1} {:.4} {:.4} {:.4} {:.1} {:.4e}", r.epoch, r.time_myr, r.sea_m, r.land_share, r.mean_ocean_depth_m, r.mean_land_m, r.median_floor_myr, r.oldest_floor_myr, r.shelf_share, r.cont_area_share, r.cont_dry_share, r.mean_cont_m, r.cont_km3);
            }
            let _ = writeln!(w, "# water_m3 {:.6e} radius_m {:.1} crust_km {:.4} secs {:.0}", g.facts.water_m3, g.facts.radius_m, g.facts.tect[0].crust_km, t0.elapsed().as_secs_f64());
        }
        println!("[globe land {tag}] dumped {} in {:.0} s; mean land over epochs {:.4}", path.display(), t0.elapsed().as_secs_f64(), g.rows.iter().map(|r| r.land_share).sum::<f64>() / g.rows.len() as f64);
    }
}

/// GLOBE LAND: the porous sediment law (`porous_sed_dry_m`) is Crosby, McKenzie & Sclater 2006's correction with their
/// burial density, rises with the sediment, inverts exactly, and agrees with the other sourced correction, Schroeder
/// 1984's s = 0.224 S + 900 (1 - exp(-S / 1800)) as Hillier & Watts 2005 apply it (`globeland.md` 2c), within 5 % for
/// bulk columns of 30 m to 1.5 km. Thick columns lose their pores (the 2.8 Mg/m3 cap) and stand as the grains do.
#[test]
fn porous_sediment_stands_as_the_sourced_corrections_say() {
    let mut last = 0.0;
    for i in 1..400 {
        let book = i as f64 * 25.0;
        let d = porous_sed_dry_m(book);
        assert!(d > last, "rises with the sediment at {book} m");
        last = d;
        assert!((porous_sed_of_dry(d) - book).abs() < 1e-6 * book.max(1.0), "inverts at {book} m");
    }
    for book in [10.0, 50.0, 100.0, 400.0, 850.0] {
        // the bulk thickness: the grains' over the column's solid share, from the dry height back to the wet shallowing
        let wet = porous_sed_dry_m(book) * RHO_M / (RHO_M - RHO_W);
        // solve the bulk thickness T from the grains (the same law, written out)
        let (b, k) = (SED_RHO0 - RHO_W, SED_RHO_PER_M);
        let t = (-b + (b * b + 2.0 * k * book * (SED_RHO_MAX - RHO_W)).sqrt()) / k;
        let schroeder = 0.224 * t + 900.0 * (1.0 - (-t / 1800.0).exp());
        assert!((wet / schroeder - 1.0).abs() < 0.05, "{book} m of grains (bulk {t:.0} m): Crosby {wet:.0} m against Schroeder {schroeder:.0} m");
        println!("[globe land] sediment {book} m of grains, bulk {t:.0} m: shallows the floor {wet:.0} m (Schroeder {schroeder:.0} m; version 6's rock at 2400: {:.0} m)", book * (RHO_M - RHO_S) / (RHO_M - RHO_W));
    }
    // a column past the law's depth has no pores below 2140 m: each further metre of grains stands as rock of 2.8 Mg/m3
    let (a, b) = (porous_sed_dry_m(5000.0), porous_sed_dry_m(5001.0));
    assert!(((b - a) - (RHO_M - SED_RHO_MAX) / RHO_M).abs() < 1e-6);
}

/// GLOBE LAND: with every land switch off a run is the globe as it was, to the byte; with them on the continental book is
/// exact every step, the sea holds the world's water, the deep floor takes its share of the load, and the run repeats.
#[test]
fn the_land_switches_keep_the_books_and_off_changes_nothing() {
    // GLOBE LAND v18: the default is the flipped world; "the globe as it was" is `start_with(.., Land::off())`, and its bytes at the dump are
    // the switches-off id (ecc9b1c2; `id_check_dump` with `ID_LAND=off`)
    let plain = {
        let mut g = Globe::start_with(5, 16, Facts::earth(), Land::off());
        g.run();
        g.to_bytes()
    };
    let off = {
        let mut g = Globe::start(5, 16, Facts::earth()).with_land(Land::off());
        g.run();
        g.to_bytes()
    };
    assert!(plain == off, "switches off: the same bytes");
    let run_on = || {
        let mut g = Globe::start(5, 16, Facts::earth()).with_land(Land::on());
        let mut steps = 0;
        g.run_with(|g| {
            steps += 1;
            assert_eq!(g.book(), g.book0, "the continental book at step {steps}");
        });
        g
    };
    let g = run_on();
    let water = g.sea_water_m3();
    assert!((water / g.facts.water_m3 - 1.0).abs() < 1e-9, "the sea holds {water:e} of {:e} m3", g.facts.water_m3);
    assert!(g.ledger.rained_m3 > 0, "the deep floor took a share of the load");
    let worn = g.ledger.worn_m3 as f64;
    println!("[globe land] n16 on: rained {:.3e} of {:.3e} m3 worn ({:.3}); land now {:.3}", g.ledger.rained_m3 as f64, worn, g.ledger.rained_m3 as f64 / worn, g.rows.last().unwrap().land_share);
    assert!((g.ledger.rained_m3 as f64 / worn - DEEP_SHARE).abs() < 0.02, "the rained share is the deep share");
    assert!(run_on().to_bytes() == g.to_bytes(), "the run repeats");
}

/// GLOBE LAND v2: the wear law reads Earth's relief for a height (the table, exactly at its points and between them),
/// Montgomery & Brandon's threshold only raises it, and nothing wears at or under the sea. The Earth start's crust
/// stands at ETOPO1's height under the globe's isostasy, falls down the curve, and is 35 km where ETOPO1 meets the sea.
#[test]
fn the_v2_laws_read_earths_relief_and_hypsometry() {
    for &(h, r) in RELIEF_BY_HEIGHT.iter() {
        assert!((relief_of_height_m(h) - r).abs() < 1e-9, "the table at {h} m");
    }
    assert_eq!(relief_of_height_m(-5.0), 0.0);
    assert_eq!(wear_relief_m(0.0), 0.0);
    assert!((relief_of_height_m(800.0) - (400.0 + 110.0 * 105.0 / 205.0)).abs() < 1e-9, "linear between bins");
    assert!((relief_of_height_m(9352.0) - 2.0 * RELIEF_BY_HEIGHT[15].1).abs() < 1e-9, "keeps the last bin's ratio past it");
    let rc = MB_RC_M * R20_PER_R10;
    for h in [100.0, 900.0, 2727.0] {
        let r = relief_of_height_m(h);
        assert!((wear_relief_m(h) - r / (1.0 - (r / rc).powi(2))).abs() < 1e-9 && wear_relief_m(h) >= r);
    }
    let mut last = f64::MAX;
    for i in 0..90 {
        let x = i as f64 * 0.005;
        let t = earth_start_m(x);
        assert!(t <= last + 1e-9, "the start falls down the curve at {x}");
        last = t;
    }
    assert!((earth_start_m(0.29) - (SEA_LEVEL_CRUST_M + 1.0 * RHO_M / (RHO_M - RHO_C))).abs() < 1e-6, "ETOPO1's 1 m at 0.29");
    assert!((earth_start_m(0.40) - (SEA_LEVEL_CRUST_M - 1866.0 * (RHO_M - RHO_W) / (RHO_M - RHO_C))).abs() < 1e-6, "-1866 m at 0.40, unloaded");
    assert_eq!(earth_start_m(0.0), THICKEST_M.min(SEA_LEVEL_CRUST_M + 5313.0 * RHO_M / (RHO_M - RHO_C)));
}

/// GLOBE LAND v2: the Earth start lays exactly the world's continental crust (whole m3), on about the area ETOPO1's
/// top holds it at the anchor (0.353-0.36 of an Earth), and `earth_area` on Cogley's share; every v2 switch keeps the
/// continental book every step, the sea holds the world's water, and the run repeats; `with_land` lays a globe at its
/// start again and gives the same globe as `start_with`.
#[test]
fn the_v2_switches_keep_the_books_and_start_as_earth() {
    let start = Land { earth_start: true, ..Land::v2() };
    let g0 = Globe::start_with(5, 16, Facts::earth(), start);
    let laid: i128 = g0.parcels.iter().map(|q| i128::from(q.cont_m3)).sum();
    assert_eq!(laid, g0.facts.cont_m3.round() as i128, "the world's crust, whole m3");
    let total: f64 = g0.parcels.iter().map(|q| q.area_m2).sum();
    let share = g0.parcels.iter().filter(|q| q.kind == Kind::Continent).map(|q| q.area_m2).sum::<f64>() / total;
    println!("[globe land v2] n16 Earth start: continents on {share:.3} of the surface, sea {:.0} m", g0.sea_m);
    assert!((0.33..0.39).contains(&share), "continental area {share}");
    let again = Globe::start(5, 16, Facts::earth()).with_land(start);
    assert!(again.to_bytes() == g0.to_bytes() && again.sea_m == g0.sea_m, "with_land at the start = start_with");
    let area = Globe::start_with(5, 16, Facts::earth(), Land { earth_area: true, ..start });
    let laid: i128 = area.parcels.iter().map(|q| i128::from(q.cont_m3)).sum();
    assert_eq!(laid, area.facts.cont_m3.round() as i128, "earth_area: the world's crust, whole m3");
    let share = area.parcels.iter().filter(|q| q.kind == Kind::Continent).map(|q| q.area_m2).sum::<f64>() / total;
    assert!((share - COGLEY_CONT_SHARE).abs() < 0.01, "earth_area: Cogley's share ({share})");
    for land in [start, Land::v2(), Land { relief_by_height: true, ahnert_intercept: true, ..Land::off() }] {
        let run = || {
            let mut g = Globe::start_with(5, 16, Facts::earth(), land);
            let mut steps = 0;
            g.run_with(|g| {
                steps += 1;
                assert_eq!(g.book(), g.book0, "the continental book at step {steps}");
            });
            g
        };
        let g = run();
        let water = g.sea_water_m3();
        assert!((water / g.facts.water_m3 - 1.0).abs() < 1e-9, "the sea holds {water:e} of {:e} m3", g.facts.water_m3);
        let r = g.rows.last().unwrap();
        println!("[globe land v2] n16 {land:?}: land now {:.3}, mean land {:.0} m, worn {:.2} km3/yr", r.land_share, r.mean_land_m, r.worn_km3_yr);
        assert!(run().to_bytes() == g.to_bytes(), "the run repeats");
    }
}

/// GLOBE LAND v3: the laws read their sources. Without the margins' net the arc adds Clift's arc less the other sinks and
/// sources (1180 m per area down, against 1031 with the margins netted); an erosive trench takes Table 1's erosive forearc
/// (662 m) and an accretionary one keeps its rows' sediment share (0.191), which over Table 1's own split of plate taken
/// down gives back the whole table's forearc; the regime is Clift & Vannucchi's; the wedge holds 770 km2 per km; a backarc
/// stands 2561 m over a craton, cooling with a 201 Myr time, and the frame sinks a never-hot column by a quarter of it.
#[test]
fn the_v3_laws_read_their_sources() {
    assert!((arc_per_area_margins_m() - (arc_per_area_m() + CLIFT_MARGINS_KM3_YR * 1.0e9 / CLIFT_DOWN_KM2_MYR)).abs() < 1e-6);
    assert!((arc_per_area_margins_m() - 1179.6).abs() < 0.5, "{}", arc_per_area_margins_m());
    assert!((erosive_forearc_m() - 662.4).abs() < 0.1, "{}", erosive_forearc_m());
    assert!((accretionary_share() - 0.1909).abs() < 1e-3, "{}", accretionary_share());
    // Table 1's own split of plate taken down gives back its whole-table forearc
    assert!((erosive_forearc_m() * CLIFT_EROSIVE_DOWN_KM2_MYR / CLIFT_DOWN_KM2_MYR - forearc_m()).abs() < 1e-6);
    let off = Land::off();
    let porous = Land { porous_sed: true, ..Land::off() };
    assert!(regime_erosive(80.0e3, 500.0, &off) && !regime_erosive(50.0e3, 500.0, &off) && !regime_erosive(80.0e3, 1500.0, &off));
    // the porous column stands thicker than its grains: 700 m of grains is more than a kilometre of sediment
    let t = porous_sed_bulk_m(700.0);
    assert!(t > 1000.0 && regime_erosive(80.0e3, 700.0, &off) && !regime_erosive(80.0e3, 700.0, &porous), "{t}");
    for b in [10.0, 300.0, 1500.0, 4000.0] {
        // the bulk thickness is porous_sed_dry_m's own: the dry height from it closes
        let t = porous_sed_bulk_m(b);
        let dry = (t * (RHO_M - RHO_W) - (SED_RHO_MAX - RHO_W) * b) / RHO_M;
        assert!((dry - porous_sed_dry_m(b)).abs() < 1e-6, "{b}");
    }
    assert!((WEDGE_XS_M2 - 770.3e6).abs() < 1.0);
    assert!((HOT_BACKARC_M - 2560.6).abs() < 0.1, "{HOT_BACKARC_M}");
    assert!((backarc_tau_myr() - 200.7).abs() < 0.1, "{}", backarc_tau_myr());
    assert!((hot_uplift_m(None) + HOT_BACKARC_M * HOT_SHARE_EARTH).abs() < 1e-9);
    assert!((hot_uplift_m(Some(0.0)) - HOT_BACKARC_M * (1.0 - HOT_SHARE_EARTH)).abs() < 1e-9);
    assert!(hot_uplift_m(Some(100.0)) < hot_uplift_m(Some(10.0)) && hot_uplift_m(Some(2000.0)) - hot_uplift_m(None) < 1.0);
    // Currie & Hyndman's columns: a 40 km craton stands under 500 m, a 33 km backarc at 1.5-2 km
    let airy = |h: f64| (h - SEA_LEVEL_CRUST_M) * (RHO_M - RHO_C) / RHO_M;
    let (craton, backarc) = (airy(40_000.0) + hot_uplift_m(None), airy(33_000.0) + hot_uplift_m(Some(0.0)));
    println!("[globe land v3] craton 40 km {craton:.0} m, backarc 33 km {backarc:.0} m");
    assert!((0.0..500.0).contains(&craton) && (1500.0..2000.0).contains(&backarc));
}

/// GLOBE LAND v3: each v3 switch, and all of them, keep the continental book exact every step (what goes into the mantle
/// is in `lost_m3`), the sea holds the world's water, and the run repeats; off, `dry_of` is the parcel's own height.
#[test]
fn the_v3_switches_keep_the_books() {
    let base = Land::v2();
    let all = [
        Land { margin_subducts: true, ..base },
        Land { forearc_retreat: true, ..base },
        Land { trench_regime: true, ..base },
        Land { wedge_taper: true, ..base },
        Land { hot_backarc: true, ..base },
        Land::v3(),
    ];
    for land in all {
        let run = || {
            let mut g = Globe::start_with(5, 16, Facts::earth(), land);
            let mut steps = 0;
            g.run_with(|g| {
                steps += 1;
                assert_eq!(g.book(), g.book0, "the continental book at step {steps}");
            });
            g
        };
        let g = run();
        let water = g.sea_water_m3();
        assert!((water / g.facts.water_m3 - 1.0).abs() < 1e-9, "the sea holds {water:e} of {:e} m3", g.facts.water_m3);
        let r = g.rows.last().unwrap();
        let l = &g.ledger;
        println!(
            "[globe land v3] n16 {land:?}: land now {:.3}, continents {:.3}, lost {:.3e} m3, margins {:.3e} m3, retreats {}, erosive {:.3e} m2, wedge {:.3e} m3, hot {}",
            r.land_share, r.cont_area_share, g.lost_m3 as f64, l.margin_m3 as f64, l.retreats, l.erosive_m2, l.wedge_down_m3 as f64, g.hot.len()
        );
        if land.margin_subducts {
            assert!(l.margin_m3 > 0 && g.lost_m3 >= l.margin_m3, "margins went down");
        }
        if land.trench_regime {
            assert!(l.erosive_m2 > 0.0 && l.erosive_m2 < l.area_down_m2, "both kinds of trench");
        }
        if land.hot_backarc {
            assert!(!g.hot.is_empty(), "backarcs warmed");
        }
        assert!(run().to_bytes() == g.to_bytes(), "the run repeats");
    }
    // GLOBE LAND v18: the claim is the plain globe's (no column carries a compensation of its own); the flipped default's columns do
    let g = Globe::start_with(5, 16, Facts::earth(), Land::off());
    for q in &g.parcels {
        assert_eq!(g.dry_of(q).to_bits(), q.dry_m_with(g.now, &g.land).to_bits());
    }
}

/// GLOBE LAND v4: the laws read their sources: Hyndman's conductive lid (50 km to 250 km) cools as its first mode does
/// within 0.04 past 50 Myr and holds half its heat at 120-140 Myr; the anchor is v3's (Earth's quarter of hot
/// continent); Hacker's 1.5 GPa root sits at 54.6 km; Hyndman's Moho passes Jull & Kelemen's 700 C while a column holds
/// over 0.625 of its heat; the arc with Clift's delamination put back is 1412 m (1561 with the margins).
#[test]
fn the_v4_laws_read_their_sources() {
    assert!((thermal_share(0.0) - 1.0).abs() < 1e-3, "{}", thermal_share(0.0));
    assert!(thermal_share(3000.0) < 1e-6);
    let mut last = 1.0 + 1e-9;
    for i in 0..200 {
        let t = i as f64 * 10.0;
        let f = thermal_share(t);
        assert!(f <= last, "monotone at {t}");
        last = f;
        if t >= 50.0 {
            assert!((f - (-t / backarc_tau_myr()).exp()).abs() < 0.04, "{t}: {f}");
        }
    }
    assert!(thermal_share(120.0) > 0.5 && thermal_share(140.0) < 0.5, "{} {}", thermal_share(120.0), thermal_share(140.0));
    assert!((thermal_uplift_m(None) - hot_uplift_m(None)).abs() < 1e-9);
    assert!((thermal_uplift_m(Some(0.0)) - hot_uplift_m(Some(0.0))).abs() < 5.0);
    assert!((founder_depth_m() - 54_600.0).abs() < 50.0, "{}", founder_depth_m());
    assert!((CM_ARC_CRUST_M - 38_700.0).abs() < 1e-9 && CM_ARC_CRUST_M > ARC_IS_CONTINENT_M);
    assert!((moho_c(1.0) - 850.0).abs() < 1e-9 && (moho_c(0.0) - 450.0).abs() < 1e-9 && moho_c(0.6) < FOUNDER_MOHO_C && moho_c(0.65) > FOUNDER_MOHO_C);
    let off = Land::v2();
    let margins = Land { margin_subducts: true, ..off };
    assert!((arc_per_area_v4_m(&off) - (arc_per_area_m() + CLIFT_DELAMINATION_KM3_YR * 1.0e9 / CLIFT_DOWN_KM2_MYR)).abs() < 1e-6);
    assert!((arc_per_area_v4_m(&off) - 1411.6).abs() < 0.5, "{}", arc_per_area_v4_m(&off));
    assert!((arc_per_area_v4_m(&margins) - 1560.5).abs() < 0.5, "{}", arc_per_area_v4_m(&margins));
    // Currie & Hyndman's columns stand as v3's did: a cold 40 km craton under 500 m, a 33 km backarc at 1.5-2 km
    let airy = |h: f64| (h - SEA_LEVEL_CRUST_M) * (RHO_M - RHO_C) / RHO_M;
    let (craton, backarc) = (airy(40_000.0) + thermal_uplift_m(None), airy(33_000.0) + thermal_uplift_m(Some(0.0)));
    println!("[globe land v4] craton 40 km {craton:.0} m, backarc 33 km {backarc:.0} m; half the heat at {:.0} Myr", (0..400).find(|&t| thermal_share(t as f64) < 0.5).unwrap());
    assert!((0.0..500.0).contains(&craton) && (1500.0..2000.0).contains(&backarc));
}

/// GLOBE LAND v4: each v4 switch, and `v4`, keep the continental book exact every step (foundered roots are in
/// `lost_m3`), the sea holds the world's water, the run repeats to the bit (bytes and heights); with `raster_cover` the
/// map holds exactly the crust of the parcels it shows; the trench census sums to the trench line.
#[test]
fn the_v4_switches_keep_the_books() {
    let base = Land { margin_subducts: true, forearc_retreat: true, trench_regime: true, wedge_taper: true, ..Land::v2() };
    let all = [
        Land { thermal: true, ..base },
        Land { thermal: true, thermal_backarc: true, ..base },
        Land { thermal: true, founder: true, ..base },
        Land { raster_cover: true, ..base },
        Land { arc_thick: true, ..base },
        Land::v4(),
        Land { founder: false, ..Land::v4() },
    ];
    for land in all {
        let run = || {
            let mut g = Globe::start_with(5, 16, Facts::earth(), land);
            let mut steps = 0;
            g.run_with(|g| {
                steps += 1;
                assert_eq!(g.book(), g.book0, "the continental book at step {steps}");
            });
            g
        };
        let g = run();
        let water = g.sea_water_m3();
        assert!((water / g.facts.water_m3 - 1.0).abs() < 1e-9, "the sea holds {water:e} of {:e} m3", g.facts.water_m3);
        let tc = g.trench_census();
        let line: f64 = tc.ocean_km.iter().chain(tc.cont_km.iter()).sum();
        assert!((line - g.trench_line_km()).abs() <= 1e-6 * line.max(1.0), "census {line} line {}", g.trench_line_km());
        let r = g.rows.last().unwrap();
        println!(
            "[globe land v4] n16 {land:?}: land now {:.3}, continents {:.3}, lost {:.3e} m3, foundered {:.3e} m3, heated {}, covered {}",
            r.land_share, r.cont_area_share, g.lost_m3 as f64, g.foundered_m3 as f64, g.heat_at.len(), g.cover.len()
        );
        assert!(g.lost_m3 >= g.foundered_m3 && g.foundered_m3 >= 0);
        if land.thermal {
            assert!(!g.heat_at.is_empty(), "columns heated");
        }
        if !land.founder {
            assert_eq!(g.foundered_m3, 0);
        }
        if land.raster_cover {
            // the crust standing on the map is the crust of the parcels it shows
            let r2 = g.facts.radius_m * g.facts.radius_m;
            let shown: f64 = (0..g.owner.len()).map(|c| { let q = &g.parcels[g.owner[c] as usize]; q.cont_m3 as f64 / g.area_of(q) * g.grid.sr[c] * r2 }).sum();
            let mut seen = vec![false; g.parcels.len()];
            let mut held = 0.0;
            for &k in &g.owner {
                if !seen[k as usize] {
                    seen[k as usize] = true;
                    held += g.parcels[k as usize].cont_m3 as f64;
                }
            }
            assert!((shown / held - 1.0).abs() < 1e-9, "{shown:e} vs {held:e}");
        }
        let h = g.heights();
        let g2 = run();
        assert!(g2.to_bytes() == g.to_bytes(), "the run repeats");
        assert!(g2.heights().iter().zip(&h).all(|(a, b)| a.to_bits() == b.to_bits()), "the heights repeat");
    }
}

/// GLOBE LAND v2 (diagnostic): what the realm takes from the globe, for a seed (`LAND_SEED`, default 22) at n64, with
/// the land switches off and under `GLOBE_LAND` (default v2): the realm's parcel (chosen as the planet chooses it) and,
/// per ground, the sea, the footprint's land share and continental mean height, and which boundaries run near it.
#[test]
#[ignore]
fn land_realm_record() {
    use crate::world::settings::Settings as WorldSettings;
    use crate::world::voxel_planet::{present_lat_deg, realm_cell};
    let seed: u32 = std::env::var("LAND_SEED").ok().and_then(|s| s.parse().ok()).unwrap_or(22);
    let n: usize = std::env::var("LAND_N").ok().and_then(|s| s.parse().ok()).unwrap_or(64);
    let other = match std::env::var("GLOBE_LAND").ok().as_deref() {
        None | Some("") => Land::v2(),
        _ => Land::from_env(),
    };
    // `LAND_REALM_SKIP_OFF`: only the switched run (the off record does not change with new switches)
    let skip_off = std::env::var("LAND_REALM_SKIP_OFF").is_ok();
    for (tag, land) in [("off", Land::off()), ("land", other)] {
        if skip_off && tag == "off" {
            continue;
        }
        let mut g = Globe::start_with(seed, n, Facts::of_seed(seed), land);
        g.run();
        let h = g.heights();
        let (cell, parcel) = realm_cell(&g, &h, &WorldSettings::of(seed), present_lat_deg(seed));
        let (la, lo) = lat_lon(g.grid.centre[cell]);
        println!("[realm {tag}] seed {seed} n{n} {land:?}: cell {cell} ({la:.2}, {lo:.2}), parcel {parcel}, land now {:.3}", g.rows.last().unwrap().land_share);
        // GLOBE LAND v10 (`Land::slow_rift`): the realm's rift record now
        if let Some(x) = g.rift_note(parcel) {
            println!("[realm {tag}] rift: start {:.1} slow until {:.1} broken {:?} rate {:.2} mm/yr strain {:.2e} /s, {:.0} km off, {} columns", x.start_myr, x.slow_until_myr, x.broken_myr, x.rate_mm_yr, x.strain_rate_s, x.km, x.beta_by_km.len());
        }
        // `LAND_REALM_CELL_ONLY`: the realm's cell and parcel only, not its history (half the cost)
        if std::env::var("LAND_REALM_CELL_ONLY").is_ok() {
            // `realm_cell` gives the parcel's id; the cell's owner is that parcel
            let (b, q) = (&g.parcels[g.owner[cell] as usize], h[cell]);
            assert_eq!(b.id, parcel);
            println!("[realm {tag}] now: cont {} crust {:.0} sed {:.0} beta {:.2} height {q:.0} sea {:.0}", (b.kind == Kind::Continent) as u8, b.cont_m3 as f64 / g.area_of(b), b.sed_m3 as f64 / g.area_of(b), b.beta, g.sea_m);
            // GLOBE LAND v8: under `area_remap` the cell's column is its parcels' shares, not its owner's
            if g.land.area_remap {
                let (cr, sd, cs) = g.cell_mix(cell);
                println!("[realm {tag}] cell: continental share {cs:.2} crust {cr:.0} sed {sd:.0}");
            }
            continue;
        }
        let spots = Globe::history_at_with(seed, n, parcel, land);
        for (k, s) in spots.iter().enumerate() {
            let near = |b: Bound| s.near[b as usize].map(|x| format!("{:.0}", x.km)).unwrap_or_else(|| "-".to_string());
            println!(
                "[realm {tag}] g{k:>2} t {:>5.0}: found {} cont {} crust {:>6.0} sed {:>5.0} height {:>6.0} sea {:>5.0} margin {:?} foot_land {:.2} foot_m {:>6.0} foot_cont_m {:>6.0} lat {:>6.1} | ridge {} rift {} arc {} down {} trench {} collision {}",
                s.time_myr, s.found as u8, s.continent as u8, s.crust_m, s.sed_m, s.height_m, s.sea_m, s.margin, s.foot_land, s.foot_m, s.foot_cont_m, s.lat_deg,
                near(Bound::Ridge), near(Bound::Rift), near(Bound::Arc), near(Bound::Down), near(Bound::Trench), near(Bound::Collision)
            );
        }
    }
}

/// GLOBE LAND v2 (diagnostic): what grows the continents' area over a run (`LAND_SEEDS`, `LAND_N`, `GLOBE_LAND`): per
/// epoch, the continental cells' share of the surface and the area added by stretched margins (`Ledger::stretched_m2`),
/// arc parcels promoted to continent, and sea floor closed inside continents (`Ledger::closed_m2`), as shares.
#[test]
#[ignore]
fn land_area_budget() {
    let n: usize = std::env::var("LAND_N").ok().and_then(|s| s.parse().ok()).unwrap_or(32);
    let seeds = std::env::var("LAND_SEEDS").unwrap_or_else(|_| "e3".to_string());
    for s in seeds.split(',') {
        let (earth, seed) = (s.starts_with('e'), s[1..].parse::<u32>().unwrap());
        let facts = if earth { Facts::earth() } else { Facts::of_seed(seed) };
        let mut g = Globe::start(seed, n, facts).with_land(Land::from_env());
        g.trace.on = true;
        let total: f64 = g.grid.sr.iter().sum::<f64>() * g.facts.radius_m * g.facts.radius_m;
        let cell = total / g.grid.sr.len() as f64;
        let mut last = (g.ledger, g.trace.promoted, g.rows.len());
        let mut lt = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let mut l0_time = g.now;
        let share = |g: &Globe| (0..g.owner.len()).filter(|&c| g.parcels[g.owner[c] as usize].kind == Kind::Continent).map(|c| g.grid.sr[c]).sum::<f64>() / g.grid.sr.iter().sum::<f64>();
        let mut prev = share(&g);
        println!("[land area {s}] start: continents on {prev:.4}");
        g.run_with(|g| {
            if g.rows.len() != last.2 {
                let now = share(g);
                println!(
                    "[land area {s}] e{:>2}: continents {now:.4} (d {:+.4}); stretched {:+.4}, promoted {:+.4}, closed {:+.4}",
                    g.rows.len() - 1,
                    now - prev,
                    (g.ledger.stretched_m2 - last.0.stretched_m2) / total,
                    (g.trace.promoted - last.1) as f64 * cell / total,
                    (g.ledger.closed_m2 - last.0.closed_m2) / total
                );
                let t = &g.trace;
                println!(
                    "[land area {s}] e{:>2}: joined {:.4} front {:.4} patch {:.4} ring {:.4}; sea {:.0} m",
                    g.rows.len() - 1,
                    (t.joined_m2 - lt.0) / total,
                    (t.closed_front_m2 - lt.1) / total,
                    (t.closed_patch_m2 - lt.2) / total,
                    (t.closed_ring_m2 - lt.3) / total,
                    g.sea_m
                );
                lt = (t.joined_m2, t.closed_front_m2, t.closed_patch_m2, t.closed_ring_m2);
                let (l, l0) = (&g.ledger, &last.0);
                let span = g.rows.last().map(|r| r.time_myr).unwrap_or(0.0) - l0_time;
                l0_time = g.rows.last().map(|r| r.time_myr).unwrap_or(0.0);
                let km3_yr = |v: i128| v as f64 * 1.0e-9 / (span.max(1e-9) * 1.0e6);
                let hot = (0..g.owner.len())
                    .filter(|&c| {
                        let q = &g.parcels[g.owner[c] as usize];
                        q.kind == Kind::Continent && g.hot.get(&q.id).is_some_and(|&t| g.now - t < 1.0)
                    })
                    .map(|c| g.grid.sr[c])
                    .sum::<f64>()
                    / (0..g.owner.len()).filter(|&c| g.parcels[g.owner[c] as usize].kind == Kind::Continent).map(|c| g.grid.sr[c]).sum::<f64>();
                println!(
                    "[land area {s}] e{:>2}: v3 margins down {:.4} ({:.3} km3/yr), retreat {:.4} ({} cells, moved {:.3} km3/yr), erosive {:.2} of area down, wedge down {:.3} km3/yr, forearc {:.3} km3/yr, arc {:.3} km3/yr, sed down {:.3} km3/yr; active backarc {:.3} of continent; book {}",
                    g.rows.len() - 1,
                    (l.margin_m2 - l0.margin_m2) / total,
                    km3_yr(l.margin_m3 - l0.margin_m3),
                    (l.retreat_m2 - l0.retreat_m2) / total,
                    l.retreats - l0.retreats,
                    km3_yr(l.retreat_moved_m3 - l0.retreat_moved_m3),
                    (l.erosive_m2 - l0.erosive_m2) / (l.area_down_m2 - l0.area_down_m2).max(1.0),
                    km3_yr(l.wedge_down_m3 - l0.wedge_down_m3),
                    km3_yr(l.forearc_m3 - l0.forearc_m3),
                    km3_yr(l.arc_m3 - l0.arc_m3),
                    km3_yr(l.sed_down_m3 - l0.sed_down_m3),
                    hot,
                    g.book() - g.book0
                );
                prev = now;
                last = (g.ledger, g.trace.promoted, g.rows.len());
            }
        });
    }
}

/// GLOBE LAND v5: the new constants read as their sources print them (`globeland5-arcshelf.md`, `globeland5-plates.md`).
#[test]
fn the_v5_laws_read_their_sources() {
    // Forsyth & Uyeda 1975 Table 6: slab pull over slab resistance is their terminal velocity, ~7 cm/yr; the drag under
    // continents is "approximately eight times" the oceanic; slab pull ~18 x ridge push per km
    let terminal = FU_SLAB_PULL / FU_SLAB_RESIST;
    assert!((7.0..7.5).contains(&terminal), "{terminal}");
    let cont = (FU_DRAG + FU_CONT_DRAG) / FU_DRAG;
    assert!((7.5..8.5).contains(&cont), "{cont}");
    assert!((FU_SLAB_PULL / FU_RIDGE_PUSH - 17.9).abs() < 0.1);
    assert!(FU_SUCTION > FU_RIDGE_PUSH && FU_SUCTION < FU_SLAB_RESIST);
    // Scholl & Stern's 200-250 km massif; Bradley's 1/3 mile platform per 100 kyr; the LGM fall's 120-135 m
    assert!((200.0e3..=250.0e3).contains(&ARC_SPREAD_M));
    assert!((PLANE_M_MYR - 5364.48).abs() < 0.01, "{PLANE_M_MYR}");
    assert!((120.0..=135.0).contains(&SWING_M) && SWING_M > SHELF_FILL_M);
}

/// GLOBE LAND v5: each v5 switch alone on `v4` and all together keep the continental book every step, the sea holds the
/// world's water, the run repeats to the bit; the arc's crust is all laid (the ledger's arc = the crust made), planing
/// moves only what the ledger says, and the Forsyth & Uyeda drive leaves every plate turning.
#[test]
fn the_v5_switches_keep_the_books() {
    let all = [
        Land { arc_spread: true, ..Land::v4() },
        Land { plate_drive: true, ..Land::v4() },
        Land { shelf: true, ..Land::v4() },
        Land::v5(),
    ];
    for land in all {
        let run = || {
            let mut g = Globe::start_with(5, 16, Facts::earth(), land);
            let mut steps = 0;
            g.run_with(|g| {
                steps += 1;
                assert_eq!(g.book(), g.book0, "the continental book at step {steps}");
                if g.land.plate_drive {
                    assert!(g.plates.iter().all(|p| p.omega.is_finite() && p.omega >= 0.0), "finite turns");
                }
            });
            g
        };
        let g = run();
        let water = g.sea_water_m3();
        assert!((water / g.facts.water_m3 - 1.0).abs() < 1e-9, "the sea holds {water:e} of {:e} m3", g.facts.water_m3);
        let r = g.rows.last().unwrap();
        println!(
            "[globe land v5] n16 {land:?}: land now {:.3}, continents {:.3}, arc {:.3e} m3, foundered {:.3e} m3, planed {:.3e} m3, rms {:.1} mm/yr",
            r.land_share, r.cont_area_share, g.ledger.arc_m3 as f64, g.foundered_m3 as f64, g.ledger.planed_m3 as f64, g.rms_mm_yr()
        );
        assert!(g.ledger.arc_m3 > 0);
        if land.shelf {
            assert!(g.ledger.planed_m3 >= 0);
        } else {
            assert_eq!(g.ledger.planed_m3, 0);
        }
        let h = g.heights();
        let g2 = run();
        assert!(g2.to_bytes() == g.to_bytes(), "the run repeats");
        assert!(g2.heights().iter().zip(&h).all(|(a, b)| a.to_bits() == b.to_bits()), "the heights repeat");
    }
}


/// GLOBE LAND v6: the arc root, slab and margin constants read their sources (`globeland6-arcs.md`,
/// `globeland6-plates.md`, `globe-v6.md` 3b, `prem.md`).
#[test]
fn the_v6_laws_read_their_sources() {
    // Jagoutz & Kelemen 2015: unstable at 1.0-1.2 GPa (Jagoutz & Behn: ~40 km), delta-rho 40-280 kg/m3; Behn & Kelemen
    // 2006: primitive gabbronorite ~100 kg/m3 over the mantle
    let d = arc_root_depth_m();
    assert!((36.0e3..=44.0e3).contains(&d), "{d}");
    assert!((40.0..=280.0).contains(&ARC_ROOT_DRHO));
    // a root lowers its column; crust above the depth is untouched
    assert!(arc_root_m(60.0e3, 30.0e3) < 0.0 && arc_root_m(35.0e3, 30.0e3) == 0.0 && arc_root_m(60.0e3, 0.0) == 0.0);
    // Kohistan's ~12 km preserved dense layer caps the root
    assert!((ARC_ROOT_MAX_M - 12.0e3).abs() < 1.0 && arc_root_m(90.0e3, 60.0e3) == arc_root_m(80.0e3, 60.0e3));
    // Watts & Steckler's 100-300 km; the upper mantle's 670 km; Syracuse & Abers' 105 km under Stern's 100-200 km
    assert!((100.0e3..=300.0e3).contains(&MARGIN_W_M));
    assert!((SLAB_FULL_M - 670.0e3).abs() < 1.0);
    assert!(((SLAB_ARC_M / 1.0e3) - (150.0f64.hypot(105.0))).abs() < 1.0);
    assert!(slab_pull_share(0.0) == 0.0 && slab_pull_share(SLAB_FULL_M * 2.0) == 1.0);
}

/// GLOBE LAND v6: each v6 switch alone on `v5` and all together keep the continental book every step, the sea holds the
/// world's water (with the margin's sub-cell columns), the run repeats to the bit, and the slabs' lengths stay finite.
#[test]
fn the_v6_switches_keep_the_books() {
    let all = [
        Land { arc_root: true, ..Land::v5() },
        Land { slab_life: true, ..Land::v5() },
        Land { margin_taper: true, ..Land::v5() },
        Land { plate_life: true, ..Land::v5() },
        Land::v6(),
    ];
    for land in all {
        let run = || {
            let mut g = Globe::start_with(5, 16, Facts::earth(), land);
            let mut steps = 0;
            g.run_with(|g| {
                steps += 1;
                assert_eq!(g.book(), g.book0, "the continental book at step {steps}");
                assert!(g.slab.values().all(|s| s.len_m.is_finite() && s.len_m >= 0.0), "finite slabs");
                if !g.land.slab_life {
                    assert!(g.slab.is_empty());
                }
            });
            g
        };
        let g = run();
        let water = g.sea_water_m3();
        assert!((water / g.facts.water_m3 - 1.0).abs() < 1e-9, "the sea holds {water:e} of {:e} m3", g.facts.water_m3);
        let (sub, cell) = g.surface();
        let a: f64 = sub.iter().map(|x| x.1).sum();
        let area = 4.0 * std::f64::consts::PI * g.facts.radius_m * g.facts.radius_m;
        assert!((a / area - 1.0).abs() < 1e-6, "the sub-cell columns cover the world: {a:e} of {area:e}");
        assert_eq!(cell.len(), g.grid.centre.len());
        let r = g.rows.last().unwrap();
        println!(
            "[globe land v6] n16 {land:?}: land now {:.3}, continents {:.3}, arc {:.3e} m3, slabs {}, plates {}",
            r.land_share, r.cont_area_share, g.ledger.arc_m3 as f64, g.slab.len(), g.plates.len()
        );
        assert!(g.ledger.arc_m3 > 0);
        let h = g.heights();
        let g2 = run();
        assert!(g2.to_bytes() == g.to_bytes(), "the run repeats");
        assert!(g2.heights().iter().zip(&h).all(|(a, b)| a.to_bits() == b.to_bits()), "the heights repeat");
    }
}

/// GLOBE LAND v7: the constants inside their sources' ranges (docs/WORLD-GLOBE.md section 33; `globeland7*.md`).
#[test]
fn the_v7_laws_read_their_sources() {
    // CRUST1.0's coasts: the crust thins seaward from the hinge, every cell under the inland crust
    assert!(NECK_CRUST_M[0] > NECK_CRUST_M[1] && NECK_CRUST_M[1] > NECK_CRUST_M[2] && NECK_CRUST_M[0] < NECK_INLAND_M);
    assert!((37.0e3..=38.5e3).contains(&NECK_INLAND_M));
    // Angevine et al. 1990: D = E Te^3 / (12 (1 - nu^2)) with E 7e10, nu 0.25 gives 1e21 N m at Te ~5.4 km
    let d = |te: f64| FLEX_E * te.powi(3) / (12.0 * (1.0 - FLEX_NU * FLEX_NU));
    assert!((d(5.4e3) / 1.0e21 - 1.0).abs() < 0.05, "{:e}", d(5.4e3));
    // Close et al. 2009: rifted margins' Te from ~5 to 40-60 km
    assert!((5.0e3..=60.0e3).contains(&FLEX_TE_M));
    // Angevine's alpha for 1e21 N m under air (rho_m - 0): 18.7 km (their rho_m 3330); ours on rho_m 3300
    let a = |dd: f64| (4.0 * dd / (RHO_M * FLEX_G)).powf(0.25);
    assert!((a(1.0e21) / 18.7e3 - 1.0).abs() < 0.02, "{}", a(1.0e21));
    assert!((flex_alpha_m() - a(d(FLEX_TE_M))).abs() < 1e-6);
}

/// GLOBE LAND v7: each v7 switch alone on `v6`, and `v7`, at n16: the continental book exact every step, the sea holds
/// the world's water, the plate's flexure moves compensation without making it, the run and its heights repeat to the
/// bit; with the switches off nothing of v7 is laid.
#[test]
fn the_v7_switches_keep_the_books() {
    let off = Globe::start_with(5, 16, Facts::earth(), Land::v6());
    assert!(off.flex_m.is_empty());
    let all = [
        Land { cover_match: true, ..Land::v6() },
        Land { rift_neck: true, ..Land::v6() },
        Land { margin_flex: true, ..Land::v6() },
        Land { start_margins: true, ..Land::v6() },
        Land { coastal_plain: true, ..Land::v6() },
        Land { river_route: true, ..Land::v6() },
        Land::v7(),
        Land { river_route: true, ..Land::v7() },
    ];
    for land in all {
        let run = || {
            let mut g = Globe::start_with(5, 16, Facts::earth(), land);
            let mut steps = 0;
            g.run_with(|g| {
                steps += 1;
                assert_eq!(g.book(), g.book0, "the continental book at step {steps}");
                if g.land.margin_flex {
                    assert_eq!(g.flex_m.len(), g.grid.centre.len());
                    assert!(g.flex_m.iter().all(|x| x.is_finite()));
                } else {
                    assert!(g.flex_m.is_empty());
                }
            });
            g
        };
        let g = run();
        let water = g.sea_water_m3();
        assert!((water / g.facts.water_m3 - 1.0).abs() < 1e-9, "the sea holds {water:e} of {:e} m3", g.facts.water_m3);
        if land.margin_flex {
            // the plate moves the sediment's compensation: the flexure sums to nothing against the loads' own
            let (sum, load): (f64, f64) = (g.flex_m.iter().sum(), g.flex_m.iter().map(|x| x.abs()).sum());
            assert!(sum.abs() <= 1e-3 * load.max(1.0), "flexure sums to {sum} against {load}");
        }
        if land.start_margins {
            // the start's margins are stretched continent
            let s = Globe::start_with(5, 16, Facts::earth(), land);
            assert!(s.parcels.iter().any(|q| q.kind == Kind::Continent && q.beta > 1.0));
            assert_eq!(s.book(), s.book0);
        }
        let r = g.rows.last().unwrap();
        println!("[globe land v7] n16 {land:?}: land now {:.3}, continents {:.3}, sea {:.0} m", r.land_share, r.cont_area_share, g.sea_m);
        let h = g.heights();
        let g2 = run();
        assert!(g2.to_bytes() == g.to_bytes(), "the run repeats");
        assert!(g2.heights().iter().zip(&h).all(|(a, b)| a.to_bits() == b.to_bits()), "the heights repeat");
    }
}

/// GLOBE LAND v8: the laws' numbers as measured and sourced: the thermal end members (CRUST1.0's cratons and arcs and
/// rifts under the globe's law, `globeland8-lane.md` 2) carried by the heat left; the remap's kernel inside a cell's
/// reach; the ridge push by age, the deep sea's flux share and the overriding plates' share as their sources give them.
#[test]
fn the_v8_laws_read_their_sources() {
    assert_eq!(thermal_earth_m(None), THERMAL_COLD_M);
    // at the event the column holds all its heat (the series' 200 odd modes sum to one within 1e-4)
    assert!(thermal_share(0.0) > 0.9999);
    assert!((thermal_earth_m(Some(0.0)) - (THERMAL_COLD_M + (THERMAL_HOT_M - THERMAL_COLD_M) * thermal_share(0.0))).abs() < 1e-9);
    assert!((thermal_earth_m(Some(0.0)) - THERMAL_HOT_M).abs() < 0.1);
    assert!(THERMAL_COLD_M < 0.0 && THERMAL_HOT_M > 0.0 && THERMAL_HOT_M - THERMAL_COLD_M < HOT_BACKARC_M);
    // the heat decays between them
    let (a, b) = (thermal_earth_m(Some(50.0)), thermal_earth_m(Some(500.0)));
    assert!(THERMAL_HOT_M > a && a > b && b > THERMAL_COLD_M);
    assert!(REMAP_SIGMA < 1.0 && REMAP_REACH >= 1.0 && REMAP_REACH <= 2.0 && REMAP_ROUNDS >= 10);
    // T&S 6-405: the ridge push grows linearly with the age of the floor it acts on, to F&U's 100 Myr push
    assert_eq!(ridge_push_share(0.0), 0.0);
    assert!((ridge_push_share(50.0) - 0.5).abs() < 1e-12);
    assert_eq!(ridge_push_share(150.0), 1.0);
    // Chakrapani's Ganga-Brahmaputra deep-sea share; Conrad & Lithgow-Bertelloni's one third
    assert_eq!(DEEP_FLUX_SHARE, 0.09);
    assert!(DEEP_FLUX_SHARE < DEEP_SHARE);
    assert!((OVER_SHARE - 1.0 / 3.0).abs() < 1e-15);
}

/// GLOBE LAND v8 (`Land::start_inland`): the first continents' interiors stand at CRUST1.0's inland thickness, their
/// margins at the neck profile, and every m3 of the world's crust is laid.
#[test]
fn the_v8_start_stands_its_interior_at_crust1s() {
    for n in [16usize, 32] {
        let g = Globe::start_with(5, n, Facts::earth(), Land { start_inland: true, ..Land::v7() });
        let laid: i128 = g.parcels.iter().map(|q| i128::from(q.cont_m3)).sum();
        assert_eq!(laid, g.facts.cont_m3.round() as i128, "the world's crust laid");
        let inner: Vec<f64> = g.parcels.iter().filter(|q| q.kind == Kind::Continent && q.beta == 1.0).map(|q| q.thick_m()).collect();
        assert!(!inner.is_empty());
        let mean = inner.iter().sum::<f64>() / inner.len() as f64;
        assert!((mean - NECK_INLAND_M).abs() < 0.02 * NECK_INLAND_M, "n{n}: the interior at {mean:.0} m");
        let v7 = Globe::start_with(5, n, Facts::earth(), Land::v7());
        let inner7: Vec<f64> = v7.parcels.iter().filter(|q| q.kind == Kind::Continent && q.beta == 1.0).map(|q| q.thick_m()).collect();
        let mean7 = inner7.iter().sum::<f64>() / inner7.len() as f64;
        println!("[globe land v8] n{n} start interior {mean:.0} m (v7 {mean7:.0} m)");
        assert!(mean > mean7);
    }
}

/// GLOBE LAND v8: each v8 switch alone on `v7`, and `v8`, at n16: the continental book every step; with the remap, every
/// parcel's content shared out whole over the cells (its shares sum to one) and the map's crust and sediment the parcels'
/// own to rounding; the sea holds the world's water; the run and its heights repeat to the bit.
#[test]
fn the_v8_switches_keep_the_books() {
    let off = Globe::start_with(5, 16, Facts::earth(), Land::v7());
    assert!(off.remap_w.is_empty());
    let all = [
        Land { area_remap: true, ..Land::v7() },
        Land { area_remap: true, straddle: true, ..Land::v7() },
        Land { thermal_earth: true, ..Land::v7() },
        Land { slab_mass: true, ..Land::v7() },
        Land { keel_drag: true, ..Land::v7() },
        Land { ridge_age: true, ..Land::v7() },
        Land { deep_flux: true, ..Land::v7() },
        Land { suction_cap: true, ..Land::v7() },
        Land { start_inland: true, ..Land::v7() },
        Land::v8(),
        // every v8 switch together, the three kept out of `v8` too
        Land { thermal_earth: true, slab_mass: true, keel_drag: true, ..Land::v8() },
    ];
    for land in all {
        let run = || {
            let mut g = Globe::start_with(5, 16, Facts::earth(), land);
            let mut steps = 0;
            g.run_with(|g| {
                steps += 1;
                assert_eq!(g.book(), g.book0, "the continental book at step {steps}");
                assert_eq!(g.remap_w.is_empty(), !g.land.area_remap);
            });
            g
        };
        let g = run();
        let water = g.sea_water_m3();
        assert!((water / g.facts.water_m3 - 1.0).abs() < 1e-9, "the sea holds {water:e} of {:e} m3", g.facts.water_m3);
        if land.area_remap {
            let r2 = g.facts.radius_m * g.facts.radius_m;
            let mut share = vec![0.0f64; g.parcels.len()];
            for v in &g.remap_w {
                for &(k, f) in v {
                    assert!(f >= 0.0 && f.is_finite());
                    share[k as usize] += f;
                }
            }
            assert!(share.iter().all(|s| (s - 1.0).abs() < 1e-9), "every parcel shared out whole");
            let (mut cr, mut sd) = (0.0, 0.0);
            for c in 0..g.owner.len() {
                let (a, b, f) = g.cell_mix(c);
                assert!((0.0..=1.0).contains(&f));
                cr += a * g.grid.sr[c] * r2;
                sd += b * g.grid.sr[c] * r2;
            }
            let own: f64 = g.parcels.iter().map(|q| q.cont_m3 as f64).sum();
            let sed: f64 = g.parcels.iter().map(|q| q.sed_m3 as f64).sum();
            assert!((cr / own - 1.0).abs() < 1e-9, "the map holds the parcels' crust: {cr:e} of {own:e}");
            assert!((sed - sd).abs() <= 1e-9 * sed.max(1.0), "the map holds the parcels' sediment: {sd:e} of {sed:e}");
        }
        let r = g.rows.last().unwrap();
        println!("[globe land v8] n16 {land:?}: land now {:.3}, continents {:.3}, sea {:.0} m", r.land_share, r.cont_area_share, g.sea_m);
        let h = g.heights();
        let g2 = run();
        assert!(g2.to_bytes() == g.to_bytes(), "the run repeats");
        assert!(g2.heights().iter().zip(&h).all(|(a, b)| a.to_bits() == b.to_bits()), "the heights repeat");
    }
}

/// GLOBE LAND v9: the rift zone's numbers read their sources (Whitmarsh 2001's ~7 km at breakup, inside Christeson 2014's
/// 6-7 km and Tugend 2024's "~10 km to 0" final thinning; a zone inside Tugend's necking plus hyper-thinned widths and
/// at least Christeson's 225 km taper), and the dead boundary's speed is Brune 2016's slowest extension.
#[test]
fn the_v9_laws_read_their_sources() {
    assert!(RIFT_BREAK_M >= 6_000.0 && RIFT_BREAK_M <= 10_000.0);
    assert!(RIFT_ZONE_M >= 225.0e3 && RIFT_ZONE_M <= 350.0e3);
    assert!(RIFT_BREAK_M < NECK_CRUST_M[2]);
    assert!(DEAD_MM_YR > 0.0 && DEAD_MM_YR <= 2.0);
    let v9 = Land::v9();
    assert!(v9.rift_zone && !v9.plate_merge && !v9.thermal_earth);
    assert_eq!(Land { rift_zone: false, ..v9 }, Land::v8());
}

/// GLOBE LAND v9: a continent torn apart under `rift_zone` stretches across its zone before it breaks up (at n32, where
/// the 300 km zone spans cells; n16's 600 km cells hold no zone and every breakup goes straight to floor): some gaps are
/// filled by stretched continent, each at least the breakup thickness when made, and the book exact every step.
#[test]
fn the_v9_rift_zone_stretches_before_breakup() {
    for (tag, land) in [("v8", Land::v8()), ("v9", Land::v9())] {
        let mut g = Globe::start_with(5, 32, Facts::earth(), land);
        let mut steps = 0;
        let mut thin_ok = true;
        g.run_with(|g| {
            steps += 1;
            assert_eq!(g.book(), g.book0, "{tag}: the continental book at step {steps}");
            if g.land.rift_zone {
                // every gap the rift zone filled stands at least at the breakup thickness when made
                thin_ok &= g.parcels.iter().filter(|q| q.kind == Kind::Continent && q.born == g.now && q.stretched_at == g.now && q.cont_m3 > 0).all(|q| q.thick_m() >= RIFT_BREAK_M - 1.0);
            }
        });
        assert!(thin_ok, "{tag}: a gap stretched under the breakup thickness");
        println!("[globe land v9] n32 {tag}: stretched {:.4e} m2, gaps {} breakup {} stretched {} broken {}", g.ledger.stretched_m2, g.trace.gap_cells, g.trace.gap_breakup, g.trace.gap_stretched, g.trace.gap_broken);
        assert!(g.trace.gap_stretched <= g.trace.gap_breakup);
        if land.rift_zone {
            assert!(g.trace.gap_stretched > 0, "{tag}: no gap was filled by the stretched zone");
            assert_eq!(g.trace.gap_stretched + g.trace.gap_broken, g.trace.gap_breakup);
        }
    }
}

/// GLOBE LAND v9: each v9 switch alone on `v8`, `v9`, and `v9` with the measured switches, at n16: the continental book
/// every step, the sea's water, every parcel shared out whole, the run and its heights repeating to the bit, and one
/// thread and two making the same globe.
#[test]
fn the_v9_switches_keep_the_books() {
    let all = [
        Land { rift_zone: true, ..Land::v8() },
        Land { plate_merge: true, ..Land::v8() },
        Land { plate_merge: true, plate_life: true, ..Land::v8() },
        Land::v9(),
        Land { plate_merge: true, thermal_earth: true, ..Land::v9() },
    ];
    for land in all {
        let run = |th: usize| {
            set_threads(th);
            let mut g = Globe::start_with(5, 16, Facts::earth(), land);
            let mut steps = 0;
            g.run_with(|g| {
                steps += 1;
                assert_eq!(g.book(), g.book0, "the continental book at step {steps}");
            });
            set_threads(0);
            g
        };
        let g = run(1);
        let water = g.sea_water_m3();
        assert!((water / g.facts.water_m3 - 1.0).abs() < 1e-9, "the sea holds {water:e} of {:e} m3", g.facts.water_m3);
        let mut share = vec![0.0f64; g.parcels.len()];
        for v in &g.remap_w {
            for &(k, f) in v {
                share[k as usize] += f;
            }
        }
        assert!(share.iter().all(|s| (s - 1.0).abs() < 1e-9), "every parcel shared out whole");
        let r = g.rows.last().unwrap();
        println!("[globe land v9] n16 {land:?}: land now {:.3}, continents {:.3}, sea {:.0} m, plates {}", r.land_share, r.cont_area_share, g.sea_m, g.plates.len());
        let h = g.heights();
        let g2 = run(1);
        assert!(g2.to_bytes() == g.to_bytes(), "the run repeats");
        assert!(g2.heights().iter().zip(&h).all(|(a, b)| a.to_bits() == b.to_bits()), "the heights repeat");
        set_min_per_thread(64);
        let g3 = run(2);
        set_min_per_thread(0);
        assert!(g3.to_bytes() == g.to_bytes(), "one thread and two made different globes");
    }
}

/// GLOBE LAND v10: the column anchor's numbers read CRUST1.0's untouched interiors (40 quantiles about the mean,
/// ascending, mean ~0, sd 4.64 km, every column inside Zoback & Mooney's 25-55 km at sea level once laid on the 37.87 km
/// mean; heights showing under a fifth of the Airy anomaly), the correlation's shares a variance split, and the slow rift
/// Brune et al. 2016's: under 10 mm/yr, for 25-70 Myr.
#[test]
fn the_v10_laws_read_their_sources() {
    let q = &CRATON_CRUST_Q_M;
    assert!(q.windows(2).all(|w| w[0] <= w[1]));
    let mean = q.iter().sum::<f64>() / 40.0;
    let sd = (q.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / 40.0).sqrt();
    assert!(mean.abs() < 200.0, "mean {mean}");
    assert!((4_000.0..=5_200.0).contains(&sd), "sd {sd}");
    assert!(37_866.0 + q[0] >= 24_000.0 && 37_866.0 + q[39] <= 55_000.0);
    assert!(CRATON_HEIGHT_SHARE > 0.0 && CRATON_HEIGHT_SHARE < 0.2);
    let shares: f64 = CRATON_CORR.iter().map(|x| x.1).sum();
    assert!(shares > 0.8 && shares <= 1.0 && CRATON_CORR.iter().all(|x| x.0 > 0.0 && x.1 >= 0.0));
    assert!(SLOW_RIFT_MM_YR > 0.0 && SLOW_RIFT_MM_YR < 10.0);
    assert!(SLOW_RIFT_MYR.iter().all(|&t| (25.0..=70.0).contains(&t)));
    let v10 = Land::v10();
    assert!(v10.column_anchor && !v10.slow_rift && !v10.keep_slabs && !v10.no_wear);
    assert_eq!(Land { column_anchor: false, ..v10 }, Land::v9());
    assert!(!Land::off().column_anchor && !Land::off().slow_rift && !Land::off().keep_slabs && !Land::off().no_wear);
}

/// GLOBE LAND v10: `column_anchor` lays the first continents' interiors with Earth's spread (n32: the interior cells'
/// crust sd within 3.5-5.5 km against v9's one thickness), the world's crust exactly as before, and each such column's
/// compensation at (1 - `CRATON_HEIGHT_SHARE`) of its crust's Airy anomaly, opposite in sign.
#[test]
fn the_v10_start_spreads_its_interior() {
    let v9 = Globe::start_with(5, 32, Facts::earth(), Land::v9());
    let g = Globe::start_with(5, 32, Facts::earth(), Land::v10());
    assert!(v9.anchor.is_empty() && !g.anchor.is_empty());
    assert_eq!(v9.book0, g.book0, "the world's crust laid as before");
    let thick = |g: &Globe| -> Vec<f64> { g.parcels.iter().filter(|q| q.kind == Kind::Continent && q.beta <= 1.0).map(|q| q.thick_m()).collect() };
    let sd = |v: &[f64]| {
        let m = v.iter().sum::<f64>() / v.len() as f64;
        (v.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / v.len() as f64).sqrt()
    };
    let (s9, s10) = (sd(&thick(&v9)), sd(&thick(&g)));
    println!("[globe land v10] n32 interior crust sd: v9 {s9:.0} m, v10 {s10:.0} m, anchored columns {}", g.anchor.len());
    assert!(s9 < 500.0 && (3_500.0..=5_500.0).contains(&s10));
    let mean: f64 = thick(&g).iter().sum::<f64>() / thick(&g).len() as f64;
    let k = (RHO_M - RHO_C) / RHO_M;
    for q in g.parcels.iter().filter(|q| g.anchor.contains_key(&q.id)) {
        let a = g.anchor[&q.id];
        assert!(a.is_finite() && a.abs() < 3_000.0);
        // thicker than the interiors' mean: compensated lower (and the reverse); the share standing is CRATON_HEIGHT_SHARE
        if (q.thick_m() - mean).abs() > 1_000.0 {
            assert!(a * (q.thick_m() - mean) < 0.0);
            assert!((a / ((q.thick_m() - mean) * k) + (1.0 - CRATON_HEIGHT_SHARE)).abs() < 0.1, "{a} for {}", q.thick_m());
        }
    }
}

/// GLOBE LAND v10: under `slow_rift` the continental rifts register, and every one in its slow phase opens across its
/// continental edges no faster than `SLOW_RIFT_MM_YR` once the plates have been driven (n32, the book every step).
#[test]
fn the_v10_slow_rift_opens_slowly() {
    let land = Land { slow_rift: true, rift_zone: true, ..Land::v9() };
    let mut g = Globe::start_with(5, 32, Facts::earth(), land);
    let mut steps = 0;
    let mut worst = 0.0f64;
    let mut checked = 0usize;
    g.run_with(|g| {
        steps += 1;
        assert_eq!(g.book(), g.book0, "the continental book at step {steps}");
        let at: HashMap<u32, usize> = g.parcels.iter().enumerate().map(|(i, q)| (q.id, i)).collect();
        let r = g.facts.radius_m;
        for x in &g.rifts_slow {
            if g.now - x.t0 >= x.slow_myr {
                continue;
            }
            let (Some(&ia), Some(&ib)) = (at.get(&x.side_a), at.get(&x.side_b)) else { continue };
            let (a, b) = (g.parcels[ia].plate, g.parcels[ib].plate);
            if a == b {
                continue;
            }
            for c in 0..g.owner.len() {
                let pc = &g.parcels[g.owner[c] as usize];
                if pc.plate != a || pc.kind != Kind::Continent {
                    continue;
                }
                let p = g.grid.centre[c];
                for &n in g.grid.near[c].iter().take(4) {
                    let pn = &g.parcels[g.owner[n as usize] as usize];
                    if pn.plate != b || pn.kind != Kind::Continent {
                        continue;
                    }
                    let qn = g.grid.centre[n as usize];
                    let d = add(qn, p, -dot(p, qn));
                    let ld = dot(d, d).sqrt();
                    let (va, vb) = (g.vel(a, p), g.vel(b, p));
                    let open = -dot([va[0] - vb[0], va[1] - vb[1], va[2] - vb[2]], d) / ld * r * 1.0e-3;
                    if open > SLOW_RIFT_MM_YR * 1.01 && worst <= SLOW_RIFT_MM_YR * 1.01 {
                        println!("[globe land v10] slow rift over: t {:.3} plates {a} {b} open {open:.2} stored {:.2} t0 {:.2} slow {} omega {:e} {:e}", g.now, x.rate_mm_yr, x.t0, x.slow_myr, g.plates[a as usize].omega, g.plates[b as usize].omega);
                    }
                    worst = worst.max(open);
                    checked += 1;
                }
            }
        }
    });
    println!("[globe land v10] n32 slow rift: {} rifts, {checked} slow edges checked, fastest {worst:.2} mm/yr", g.rifts_slow.len());
    assert!(!g.rifts_slow.is_empty() && checked > 0);
    // judgment: 1 % over, for a plate in two slow rifts (three passes)
    assert!(worst <= SLOW_RIFT_MM_YR * 1.01, "a slow rift opened at {worst} mm/yr");
}

/// GLOBE LAND v10: each v10 switch alone on `v9`, `v10`, and `v10` with the measured switches, at n16: the continental
/// book every step, the sea's water, the run and its heights repeating to the bit, and one thread and two making the
/// same globe (bytes and heights: the anchors and rifts are not baked, the heights carry them).
#[test]
fn the_v10_switches_keep_the_books() {
    let all = [
        Land { column_anchor: true, ..Land::v9() },
        Land { slow_rift: true, ..Land::v9() },
        Land { keep_slabs: true, ..Land::v9() },
        Land { no_wear: true, ..Land::v9() },
        Land::v10(),
        Land { slow_rift: true, keep_slabs: true, ..Land::v10() },
    ];
    for land in all {
        let run = |th: usize| {
            set_threads(th);
            let mut g = Globe::start_with(5, 16, Facts::earth(), land);
            let mut steps = 0;
            g.run_with(|g| {
                steps += 1;
                assert_eq!(g.book(), g.book0, "the continental book at step {steps}");
            });
            set_threads(0);
            g
        };
        let g = run(1);
        let water = g.sea_water_m3();
        assert!((water / g.facts.water_m3 - 1.0).abs() < 1e-9, "the sea holds {water:e} of {:e} m3", g.facts.water_m3);
        let r = g.rows.last().unwrap();
        println!("[globe land v10] n16 {land:?}: land now {:.3}, sea {:.0} m, plates {}, slow rifts {}, kept {}", r.land_share, g.sea_m, g.plates.len(), g.rifts_slow.len(), g.trace.kept_plates);
        let h = g.heights();
        let g2 = run(1);
        assert!(g2.to_bytes() == g.to_bytes(), "the run repeats");
        assert!(g2.heights().iter().zip(&h).all(|(a, b)| a.to_bits() == b.to_bits()), "the heights repeat");
        set_min_per_thread(64);
        let g3 = run(2);
        set_min_per_thread(0);
        assert!(g3.to_bytes() == g.to_bytes(), "one thread and two made different globes");
        assert!(g3.heights().iter().zip(&h).all(|(a, b)| a.to_bits() == b.to_bits()), "one thread and two made different heights");
    }
}

/// GLOBE LAND v11: the keel's law reads its source: a never-heated column stands at Earth's measured craton end
/// (`THERMAL_COLD_M`) where Hyndman's cold end stood 267 m lower; a fresh thermal event has no keel; the keel returns as
/// the heat cools; nothing else in the preset moved.
#[test]
fn the_v11_keel_reads_its_source() {
    assert!((KEEL_M - 267.25).abs() < 0.5, "{KEEL_M}");
    assert_eq!(keel_m(None), KEEL_M);
    assert!((thermal_uplift_m(None) + keel_m(None) - THERMAL_COLD_M).abs() < 1e-9);
    assert!(keel_m(Some(0.0)).abs() < 0.01, "a fresh event carries no keel: {}", keel_m(Some(0.0)));
    let (a, b, c) = (keel_m(Some(50.0)), keel_m(Some(200.0)), keel_m(Some(800.0)));
    assert!(0.0 < a && a < b && b < c && c <= KEEL_M, "{a} {b} {c}");
    assert!(KEEL_M > 0.0 && KEEL_M < thermal_uplift_m(Some(0.0)).abs());
    assert_eq!(Land::v11(), Land { keel: true, ..Land::v10() });
    assert!(!Land::off().keel && !Land::v10().keel);
}

/// GLOBE LAND v11: with the keel the never-heated interior stands higher by the keel (the books and the sea's water exact,
/// the crust unmoved), and the run repeats to the bit on one thread and two.
#[test]
fn the_v11_switches_keep_the_books() {
    let g10 = Globe::start_with(5, 16, Facts::earth(), Land::v10());
    let g11 = Globe::start_with(5, 16, Facts::earth(), Land::v11());
    assert_eq!(g10.parcels.len(), g11.parcels.len(), "the keel is not a start: the same parcels");
    let (mut n, mut top) = (0, 0.0f64);
    for (a, b) in g10.parcels.iter().zip(&g11.parcels) {
        assert_eq!((a.cont_m3, a.sed_m3, a.id), (b.cont_m3, b.sed_m3, b.id), "the crust is moved by nothing");
        if a.kind == Kind::Continent {
            let d = g11.dry_of(b) - g10.dry_of(a);
            assert!(d > -1e-9 && d < KEEL_M + 1e-9, "a column's keel {d}");
            n += 1;
            top = top.max(d);
        }
    }
    assert!(n > 100 && (top - KEEL_M).abs() < 1e-6, "{n} continental columns, highest keel {top} m of {KEEL_M}");
    for land in [Land::v11(), Land { slow_rift: true, ..Land::v11() }] {
        let run = |th: usize| {
            set_threads(th);
            let mut g = Globe::start_with(5, 16, Facts::earth(), land);
            let mut steps = 0;
            g.run_with(|g| {
                steps += 1;
                assert_eq!(g.book(), g.book0, "the continental book at step {steps}");
            });
            set_threads(0);
            g
        };
        let g = run(1);
        let water = g.sea_water_m3();
        assert!((water / g.facts.water_m3 - 1.0).abs() < 1e-9, "the sea holds {water:e} of {:e} m3", g.facts.water_m3);
        let r = g.rows.last().unwrap();
        println!("[globe land v11] n16 {land:?}: land now {:.3}, sea {:.0} m", r.land_share, g.sea_m);
        let h = g.heights();
        let g2 = run(1);
        assert!(g2.to_bytes() == g.to_bytes(), "the run repeats");
        set_min_per_thread(64);
        let g3 = run(2);
        set_min_per_thread(0);
        assert!(g3.to_bytes() == g.to_bytes(), "one thread and two made different globes");
        assert!(g3.heights().iter().zip(&h).all(|(a, b)| a.to_bits() == b.to_bits()), "one thread and two made different heights");
    }
}

/// GLOBE LAND v12: with the graded plain (`Land::graded_plain`) the rivers lay load on the land they cross, the books
/// and the sea's water stay exact at every step, and the run repeats to the bit on one thread and two.
#[test]
fn the_v12_graded_plain_keeps_the_books() {
    let run = |th: usize| {
        set_threads(th);
        let mut g = Globe::start_with(5, 16, Facts::earth(), Land::v12());
        let mut steps = 0;
        g.run_with(|g| {
            steps += 1;
            assert_eq!(g.book(), g.book0, "the continental book at step {steps}");
        });
        set_threads(0);
        g
    };
    let g = run(1);
    let water = g.sea_water_m3();
    assert!((water / g.facts.water_m3 - 1.0).abs() < 1e-9, "the sea holds {water:e} of {:e} m3", g.facts.water_m3);
    assert!(g.trace.laid_graded_m3 > 0.0, "the rivers laid nothing on the land");
    println!("[globe land v12] n16: laid on land {:.3e} m3 of {:.3e} worn", g.trace.laid_graded_m3, g.ledger.worn_m3 as f64);
    let h = g.heights();
    let g2 = run(1);
    assert!(g2.to_bytes() == g.to_bytes(), "the run repeats");
    set_min_per_thread(64);
    let g3 = run(2);
    set_min_per_thread(0);
    assert!(g3.to_bytes() == g.to_bytes(), "one thread and two made different globes");
    assert!(g3.heights().iter().zip(&h).all(|(a, b)| a.to_bits() == b.to_bits()), "one thread and two made different heights");
}

/// GLOBE LAND v14: the preset's two switches. Crust collapsed is moved, not made (the continental book holds at every
/// step), a stretched margin goes under no sea floor, and one thread or two give the same globe to the bit; the channel's
/// diffusivity is Clark & Royden 2000's eq. 4 for their 15 km channel at 10^18 Pa s (3.7e10 m2/Myr).
#[test]
fn v14_collapse_and_polarity_keep_the_books_and_the_threads() {
    let d = collapse_d_m2_myr();
    assert!((d / 3.7e10 - 1.0).abs() < 0.03, "D = {d:e} m2/Myr");
    let run = |th: usize| {
        set_threads(th);
        let mut g = Globe::start_with(5, 16, Facts::earth(), Land::v14());
        let mut steps = 0;
        g.run_with(|g| {
            steps += 1;
            assert_eq!(g.book(), g.book0, "the continental book at step {steps}");
        });
        set_threads(0);
        g
    };
    let (g1, g2) = (run(1), run(2));
    assert!(g1.to_bytes() == g2.to_bytes(), "1 and 2 threads give different globes");
    let water = g1.sea_water_m3();
    assert!((water / g1.facts.water_m3 - 1.0).abs() < 1e-9, "the sea holds {water:e} of {:e} m3", g1.facts.water_m3);
    assert!(g1.trace.collapsed_m3 > 0.0, "no crust collapsed");
    assert_eq!(g1.trace.margin_under_ocean_m2, 0.0, "a stretched margin went under sea floor");
    println!("[globe land v14] n16: collapsed {:.3e} m3, margins under a continent {:.3e} m2", g1.trace.collapsed_m3, g1.trace.margin_under_cont_m2);
}

/// GLOBE LAND v16: the continental forearc's retreat. The crust it takes goes into the mantle (the continental book holds at
/// every step), one thread or two give the same globe to the bit, the rate is Clift & Vannucchi 2004's Table 2 (2.70 km/Myr over
/// erosive margins) and the preset carries it, not the default.
#[test]
fn v16_trench_loss_keeps_the_books_and_the_threads() {
    assert_eq!(TRENCH_RETREAT_M_MYR, 2700.0);
    assert!(Land::v16().trench_loss && Land::v16().margin_polarity && !Land::v14().trench_loss && !Land::off().trench_loss);
    let run = |th: usize| {
        set_threads(th);
        let mut g = Globe::start_with(5, 16, Facts::earth(), Land::v16());
        let mut steps = 0;
        g.run_with(|g| {
            steps += 1;
            assert_eq!(g.book(), g.book0, "the continental book at step {steps}");
        });
        set_threads(0);
        g
    };
    let (g1, g2) = (run(1), run(2));
    assert!(g1.to_bytes() == g2.to_bytes(), "1 and 2 threads give different globes");
    let water = g1.sea_water_m3();
    assert!((water / g1.facts.water_m3 - 1.0).abs() < 1e-9, "the sea holds {water:e} of {:e} m3", g1.facts.water_m3);
    assert!(g1.ledger.forearc_m3 > 0, "no forearc crust went down");
    println!("[globe land v16] n16: forearc {:.3e} m3 (retreat's extra {:.3e} m3), eroded {:.3e} m3", g1.ledger.forearc_m3 as f64, g1.trace.v16_loss_m3, g1.eroded_m3 as f64);
}

/// GLOBE LAND v17: the retreat's book, the arc's sourced rate and the shut seas. With `eaten_heir` the progress booked on the
/// forearc is realised, carried on or dropped and what stays sits on parcels that exist (v16 left it on ids that were gone);
/// `arc_sourced` makes 2.7 km3/yr over 3.12 km2/yr; `basin_shorten` closes a shut sea by moving the plate's nearest open-coast
/// continental parcel onto it, so the continent's crust is conserved (the continental book holds at every step) and one thread
/// or two give the same globe to the bit.
#[test]
fn v17_retreat_book_arc_and_shortening() {
    assert!((arc_sourced_m() - 2700.0 / 3.12).abs() < 1e-9, "{}", arc_sourced_m());
    let l = Land::v17();
    assert!(l.eaten_heir && l.arc_sourced && l.basin_shorten && l.trench_loss && l.collapse && l.margin_polarity);
    for old in [Land::off(), Land::v14(), Land::v16()] {
        assert!(!old.eaten_heir && !old.arc_sourced && !old.basin_shorten, "the switches are off outside the v17 preset");
    }
    let run = |th: usize| {
        set_threads(th);
        let mut g = Globe::start_with(5, 32, Facts::earth(), Land::v17());
        let mut steps = 0;
        g.run_with(|g| {
            steps += 1;
            assert_eq!(g.book(), g.book0, "the continental book at step {steps}");
        });
        set_threads(0);
        g
    };
    let (g1, g2) = (run(1), run(2));
    assert!(g1.to_bytes() == g2.to_bytes(), "1 and 2 threads give different globes");
    let t = &g1.trace;
    let stock: f64 = g1.eaten.values().sum();
    let live: std::collections::HashSet<u32> = g1.parcels.iter().map(|q| q.id).collect();
    let dead: f64 = g1.eaten.iter().filter(|(k, _)| !live.contains(k)).map(|(_, v)| *v).sum();
    // booked = realised + dropped + what stands on parcels now; nothing stands on a parcel that is gone
    let gap = t.v17_booked_m2 - t.v17_realised_m2 - t.v17_dropped_m2 - stock;
    assert!(gap.abs() <= 1e-9 * t.v17_booked_m2.max(1.0), "retreat book: booked {:e} realised {:e} dropped {:e} stock {:e}", t.v17_booked_m2, t.v17_realised_m2, t.v17_dropped_m2, stock);
    assert!(dead <= 1e-9 * t.v17_booked_m2.max(1.0), "{dead:e} m2 of progress sits on parcel ids that are gone");
    assert!(t.v17_booked_m2 > 0.0, "nothing was booked");
    println!(
        "[globe land v17] n32: booked {:.3e} m2 realised {:.3e} moved {:.3e} dropped {:.3e} stock {:.3e}; seas shortened {:.3e} m2 (coast moved {:.3e}), no coast {:.3e}",
        t.v17_booked_m2, t.v17_realised_m2, t.v17_moved_m2, t.v17_dropped_m2, stock, t.v17_short_sea_m2, t.v17_short_moved_m2, t.v17_short_nocoast_m2
    );
}

/// GLOBE LAND v18: the flip of 12-06 morning. `v18` is the ablation's pick (`v10` with collapse, the margin's polarity, the forearc's retreat
/// and the retreat's progress carried to the survivors), a preset of its own; the old world stays reachable through `Land::off()`
/// (`start_with`, `with_land`, `GLOBE_LAND=off`) and is the same world to the bit as before the flip, and the default's books close at every
/// step with one thread or two giving the same globe to the bit. GLOBE LAND v19 moved the default on to `v19` (`Land::v19`: `v18` with
/// initiation only where it is forced), so `v18` is no longer the default: the two asserts that named it so are restated in
/// `v19_is_the_default_and_v18_and_the_old_world_stay_reachable`; every assert here that does not name the default is kept.
#[test]
fn v18_is_a_preset_and_the_old_world_stays_reachable() {
    let l = Land::v18();
    assert!(l.collapse && l.margin_polarity && l.trench_loss && l.eaten_heir, "the four pieces the ablation kept");
    assert!(!l.graded_plain && !l.river_route && !l.arc_sourced && !l.basin_shorten, "the three it left out stay off");
    assert!(!l.induced_init && !l.plain_fix, "... and v18 has neither of v19's pieces");
    assert_eq!(l, Land { collapse: true, margin_polarity: true, trench_loss: true, eaten_heir: true, ..Land::v10() });
    assert_ne!(Land::standard(), l, "v19 moved the default on (the evidence: `v19_is_the_default...`)");
    assert_ne!(Land::v18(), Land::off());
    // v18 is a switch away and is itself; the old world is a switch away and is itself
    let a = Globe::start(5, 16, Facts::earth());
    assert_eq!(a.land, Land::standard());
    let v18 = Globe::start(5, 16, Facts::earth()).with_land(Land::v18());
    assert_eq!(v18.land, Land::v18());
    assert!(v18.to_bytes() == Globe::start_with(5, 16, Facts::earth(), Land::v18()).to_bytes(), "with_land(v18) is v18's start");
    // v19 changes only WHICH margins may break during the run (`induced_init`), so the first state is v18's to the bit
    assert!(v18.to_bytes() == a.to_bytes(), "v19 and v18 start from different worlds (induced_init acts on the run, not the start)");
    let off = Globe::start(5, 16, Facts::earth()).with_land(Land::off());
    assert_eq!(off.land, Land::off());
    assert!(off.to_bytes() == Globe::start_with(5, 16, Facts::earth(), Land::off()).to_bytes(), "with_land(off) is the old start");
    assert!(a.to_bytes() != off.to_bytes(), "the flips changed the first state (start margins, start interiors)");
    assert!(v18.to_bytes() != off.to_bytes(), "v18's start is not the old world's");
    let run = |th: usize| {
        set_threads(th);
        let mut g = Globe::start(5, 32, Facts::earth());
        let mut steps = 0;
        g.run_with(|g| {
            steps += 1;
            assert_eq!(g.book(), g.book0, "the continental book at step {steps}");
        });
        set_threads(0);
        g
    };
    let (g1, g2) = (run(1), run(2));
    assert!(g1.to_bytes() == g2.to_bytes(), "1 and 2 threads give different globes");
    assert!(g1.trace.v17_booked_m2 > 0.0, "the default's retreat booked nothing");
    println!("[globe land v18] n32 default: books exact at every step, 1 and 2 threads identical, retreat booked {:.3e} m2", g1.trace.v17_booked_m2);
}

/// GLOBE LAND v19: the flip. The default land is `v19` = `v18` with subduction initiated only where it is forced (`induced_init`: Stern 2004;
/// Stern & Gerya 2018 A1: a plate boundary that closes on the old floor, or a continent a collision joined this epoch). `v18` and the old world
/// stay reachable and are themselves to the bit. The default's books close at every step, one thread or two give the same globe, and on the
/// small default run every trench the world starts is a forced one: none starts by B1 alone (the spontaneous class, v2-v18's only rule).
#[test]
fn v19_is_the_default_and_v18_and_the_old_world_stay_reachable() {
    let l = Land::v19();
    assert!(l.induced_init, "v19 = v18 + induced_init");
    assert_eq!(l, Land { induced_init: true, ..Land::v18() });
    assert!(!l.graded_plain && !l.river_route && !l.plain_fix, "the graded plain set (`v19p`) is not the default");
    assert_eq!(Land::standard(), l);
    assert_ne!(Land::standard(), Land::v18());
    assert_ne!(Land::standard(), Land::off());
    assert_eq!(Land::from_env(), Land::standard(), "GLOBE_LAND unset is the default (the default reads no environment)");
    assert_eq!(Land::from_env(), Land::v19());
    let a = Globe::start(5, 16, Facts::earth());
    assert_eq!(a.land, Land::standard());
    assert!(a.to_bytes() == Globe::start_with(5, 16, Facts::earth(), Land::standard()).to_bytes(), "the default is v19");
    let run = |th: usize| {
        set_threads(th);
        let mut g = Globe::start(5, 32, Facts::earth());
        let mut steps = 0;
        g.run_with(|g| {
            steps += 1;
            assert_eq!(g.book(), g.book0, "the continental book at step {steps}");
        });
        set_threads(0);
        g
    };
    let (g1, g2) = (run(1), run(2));
    assert!(g1.to_bytes() == g2.to_bytes(), "1 and 2 threads give different globes");
    assert!(g1.trace.v17_booked_m2 > 0.0, "the default's retreat booked nothing");
    assert!(g1.ledger.initiations > 0, "the default world never starts a trench (the plate cycle stopped)");
    assert_eq!(g1.trace.v19_init_boundary + g1.trace.v19_init_collision - g1.trace.v19_init_both, g1.ledger.initiations, "every initiation is forced: by a closing boundary, by a collision, or both");
    assert!(g1.trace.v19_init_b1 >= g1.ledger.initiations, "an initiation without a B1 candidate");
    assert!(g1.trace.v19_init_b1 > g1.ledger.initiations, "every candidate broke: nothing was refused, the rule is inert");
    println!(
        "[globe land v19] n32 default: books exact at every step, 1 and 2 threads identical, initiations {} (boundary {}, collision {}, both {}), B1 candidates {} refused {}",
        g1.ledger.initiations,
        g1.trace.v19_init_boundary,
        g1.trace.v19_init_collision,
        g1.trace.v19_init_both,
        g1.trace.v19_init_b1,
        g1.trace.v19_init_b1 - g1.ledger.initiations
    );
}

/// IDENTITY CHECK (GLOBE LAND v4, for PLUMES v8): the default globe's bytes, heights and rows, written to `ID_OUT` (GLOBE LAND v18: the default is the flipped world; `ID_LAND=off` writes the old world's, whose id is ecc9b1c2).
#[test]
#[ignore]
fn id_check_dump() {
    use std::io::Write;
    let out = std::env::var("ID_OUT").unwrap();
    let mut f = std::fs::File::create(&out).unwrap();
    for (seed, n, earth) in [(3u32, 32usize, true), (22, 32, false), (3, 64, true)] {
        let facts = if earth { Facts::earth() } else { Facts::of_seed(seed) };
        let mut g = Globe::start(seed, n, facts);
        if std::env::var("ID_LAND").as_deref() == Ok("off") {
            g = g.with_land(Land::off());
        }
        g.run();
        f.write_all(&g.to_bytes()).unwrap();
        for h in g.heights() { f.write_all(&h.to_bits().to_le_bytes()).unwrap(); }
        writeln!(f, "{:?}", g.rows).unwrap();
        writeln!(f, "{:?} {} {} {}", g.ledger, g.down_m3, g.eroded_m3, g.arc_m3).unwrap();
    }
    // the plumes' path: a support field, run_each_mut
    let mut g = Globe::start(3, 32, Facts::earth());
    if std::env::var("ID_LAND").as_deref() == Ok("off") {
        g = g.with_land(Land::off());
    }
    let nc = g.grid.centre.len();
    g.run_each_mut(|g, _dt| {
        if g.support_m.len() != nc { g.support_m = (0..nc).map(|c| 300.0 * ((c as f64) * 0.37).sin()).collect(); }
    });
    f.write_all(&g.to_bytes()).unwrap();
    for h in g.heights() { f.write_all(&h.to_bits().to_le_bytes()).unwrap(); }
    writeln!(f, "{:?}", g.rows).unwrap();
}

/// GLOBE LAND v13 (diagnostic, asserts nothing): where the first continents' laid margins go. Three cohorts of start
/// parcels (the hinge, beta about 1.19; the margin's first sea cell, 1.5; its second, 2.1: `NECK_CRUST_M`), at each
/// epoch's end (spin-up included) their parcel count, area, mean crust, sediment and dry height (`Globe::dry_of`), and
/// every phase's net change to their crust and sediment as metres over the cohort's start area (`Globe::acct_*`).
/// `LAND_SEED`, `LAND_N`, `LAND_OUT`; the preset by `GLOBE_LAND`.
#[test]
#[ignore]
fn land_trace_coast() {
    use std::io::Write;
    let n: usize = std::env::var("LAND_N").ok().and_then(|s| s.parse().ok()).unwrap_or(64);
    let s = std::env::var("LAND_SEED").unwrap_or_else(|_| "e3".to_string());
    let (earth, seed) = (s.starts_with('e'), s[1..].parse::<u32>().unwrap());
    let out = std::env::var("LAND_OUT").unwrap_or_else(|_| "target/planet-cache/globeland13/runs/trace-coast.txt".to_string());
    let facts = if earth { Facts::earth() } else { Facts::of_seed(seed) };
    let mut g = Globe::start(seed, n, facts).with_land(Land::from_env());
    let pick = |lo: f64, hi: f64| -> Vec<u32> { g.parcels.iter().filter(|q| q.kind == Kind::Continent && q.beta > lo && q.beta <= hi).map(|q| q.id).collect() };
    let cohorts = [pick(1.0001, 1.3), pick(1.3, 1.8), pick(1.8, 10.0)];
    let names = ["hinge", "margin1", "margin2"];
    let area0: Vec<f64> = cohorts.iter().map(|v| v.iter().map(|&i| g.parcels[i as usize].area_m2).sum::<f64>()).collect();
    let mut f = std::io::BufWriter::new(std::fs::File::create(&out).unwrap());
    writeln!(f, "# cohorts: {:?} parcels, areas {:?} m2; preset {:?}", cohorts.iter().map(|v| v.len()).collect::<Vec<_>>(), area0, std::env::var("GLOBE_LAND").ok()).unwrap();
    writeln!(f, "t cohort what a b   (now: parcels area_share crust_m sed_m dry_m ; phases: dcrust_m dsed_m)").unwrap();
    g.acct_start(&cohorts);
    let mut prev = f64::NEG_INFINITY;
    g.run_with(|g| {
        let k = (g.now / EPOCH_MYR).round();
        if (g.now - k * EPOCH_MYR).abs() > 1e-6 || (g.now - prev).abs() < 1e-6 {
            return;
        }
        prev = g.now;
        let (_cur, acc) = g.acct_drain().unwrap();
        for (i, name) in names.iter().enumerate() {
            let mut sets = vec![false; g.parcels.iter().map(|q| q.id as usize + 1).max().unwrap_or(0)];
            for &id in &cohorts[i] {
                sets[id as usize] = true;
            }
            let ps: Vec<&Parcel> = g.parcels.iter().filter(|q| (q.id as usize) < sets.len() && sets[q.id as usize]).collect();
            let a: f64 = ps.iter().map(|q| q.area_m2).sum();
            if a > 0.0 {
                let w = |v: &dyn Fn(&Parcel) -> f64| ps.iter().map(|q| v(q) * q.area_m2).sum::<f64>() / a;
                writeln!(f, "{:.0} {name} now {} {:.2} {:.0} {:.0} {:.0}", g.now, ps.len(), a / area0[i], w(&|q| q.thick_m()), w(&|q| q.sed_m()), w(&|q| g.dry_of(q))).unwrap();
            } else {
                writeln!(f, "{:.0} {name} now 0 0 0 0 0", g.now).unwrap();
            }
            for (&(ci, what), &(dc, ds)) in &acc.net {
                if ci == i && (dc != 0 || ds != 0) {
                    writeln!(f, "{:.0} {name} {what} {:.1} {:.1}", g.now, dc as f64 / area0[i], ds as f64 / area0[i]).unwrap();
                }
            }
        }
        f.flush().unwrap();
    });
}

/// GLOBE LAND v15 (diagnostics, the load trace by kind): every step phase's exact net change to the sediment (and crust) of the continental
/// parcels and of the oceanic parcels, over the run's second half, km3/yr. `LAND_SEED`, `LAND_N`, `LAND_OUT`, `GLOBE_LAND` as `land_trace`.
#[test]
#[ignore = "diagnostic: the load's budget by kind and phase (minutes)"]
fn land_load_trace() {
    use std::io::Write;
    let n: usize = std::env::var("LAND_N").ok().and_then(|s| s.parse().ok()).unwrap_or(64);
    let s = std::env::var("LAND_SEED").unwrap_or_else(|_| "e3".to_string());
    let (earth, seed) = (s.starts_with('e'), s[1..].parse::<u32>().unwrap());
    let out = std::env::var("LAND_OUT").unwrap_or_else(|_| "target/planet-cache/globeland15/runs/load-trace.txt".to_string());
    let facts = if earth { Facts::earth() } else { Facts::of_seed(seed) };
    let mut g = Globe::start(seed, n, facts).with_land(Land::from_env());
    let from = -(EPOCHS as f64) * EPOCH_MYR / 2.0;
    let mut started = false;
    let mut t_start = 0.0;
    let mut tot: std::collections::BTreeMap<(usize, &'static str), (i128, i128)> = std::collections::BTreeMap::new();
    let mut prev_epoch_t = f64::NEG_INFINITY;
    g.run_with(|g| {
        let k = (g.now / EPOCH_MYR).round();
        if (g.now - k * EPOCH_MYR).abs() > 1e-6 || (g.now - prev_epoch_t).abs() < 1e-6 {
            return;
        }
        prev_epoch_t = g.now;
        if !started && g.now > from - 1e-6 {
            g.acct_start_kinds();
            started = true;
            t_start = g.now;
            return;
        }
        if started {
            let (_, acc) = g.acct_drain().unwrap();
            for (&key, &(dc, ds)) in &acc.net {
                let e = tot.entry(key).or_insert((0, 0));
                e.0 += dc;
                e.1 += ds;
            }
        }
    });
    let span = -t_start;
    let mut f = std::io::BufWriter::new(std::fs::File::create(&out).unwrap());
    writeln!(f, "# {s} n{n} preset {:?}: net change per phase over the last {span:.0} Myr, km3/yr (crust, sediment); kind 0 continental parcels, 1 oceanic", std::env::var("GLOBE_LAND").ok()).unwrap();
    let km3 = |v: i128| v as f64 * 1.0e-9 / (span * 1.0e6);
    for (&(i, what), &(dc, ds)) in &tot {
        writeln!(f, "{} {what:16} crust {:+.3} sed {:+.3}", ["cont ", "ocean"][i], km3(dc), km3(ds)).unwrap();
    }
    f.flush().unwrap();
}

/// GLOBE LAND v12 (diagnostic, asserts nothing): where the never-stretched interiors' crust goes. Two cohorts of start
/// parcels (A: every continental parcel at beta 1; B: those more than three cells from the sea or a stretched parcel),
/// the cohorts' crust and sediment at each epoch's end, and every step phase's net change to them, exact m3 (`Globe::acct_*`),
/// as metres over the cohort's start area. `LAND_SEED` ("e3"/"s22"), `LAND_N`, `LAND_OUT`; the preset by `GLOBE_LAND`.
#[test]
#[ignore]
fn land_trace() {
    use std::io::Write;
    let n: usize = std::env::var("LAND_N").ok().and_then(|s| s.parse().ok()).unwrap_or(64);
    let s = std::env::var("LAND_SEED").unwrap_or_else(|_| "e3".to_string());
    let (earth, seed) = (s.starts_with('e'), s[1..].parse::<u32>().unwrap());
    let out = std::env::var("LAND_OUT").unwrap_or_else(|_| "target/planet-cache/globeland12/runs/trace.txt".to_string());
    let facts = if earth { Facts::earth() } else { Facts::of_seed(seed) };
    let mut g = Globe::start(seed, n, facts).with_land(Land::from_env());
    let ok = |q: &Parcel| q.kind == Kind::Continent && q.beta <= 1.0001;
    let a: Vec<u32> = g.parcels.iter().filter(|q| ok(q)).map(|q| q.id).collect();
    // parcels are the cells at the start (id = cell)
    let mut dist = vec![u8::MAX; g.grid.centre.len()];
    let mut front: Vec<usize> = (0..g.parcels.len()).filter(|&c| !ok(&g.parcels[c])).collect();
    for &c in &front { dist[c] = 0; }
    for r in 1..=3u8 {
        let mut next = Vec::new();
        for &c in &front {
            for &m in &g.grid.near[c] {
                if dist[m as usize] == u8::MAX { dist[m as usize] = r; next.push(m as usize); }
            }
        }
        front = next;
    }
    let b: Vec<u32> = a.iter().copied().filter(|&i| dist[i as usize] == u8::MAX).collect();
    let area0: Vec<f64> = [&a, &b].iter().map(|v| v.iter().map(|&i| g.parcels[i as usize].area_m2).sum::<f64>()).collect();
    let mut f = std::io::BufWriter::new(std::fs::File::create(&out).unwrap());
    writeln!(f, "# cohorts: A {} parcels {:.4e} m2, B {} parcels {:.4e} m2; preset {:?}", a.len(), area0[0], b.len(), area0[1], std::env::var("GLOBE_LAND").ok()).unwrap();
    writeln!(f, "epoch time cohort what dcrust_m dsed_m").unwrap();
    let c0: Vec<(f64, f64)> = [&a, &b].iter().map(|v| (v.iter().map(|&i| g.parcels[i as usize].cont_m3 as f64).sum::<f64>(), v.iter().map(|&i| g.parcels[i as usize].sed_m3 as f64).sum::<f64>())).collect();
    writeln!(f, "0 {:.0} A start {:.1} {:.1}", g.now, c0[0].0 / area0[0], c0[0].1 / area0[0]).unwrap();
    writeln!(f, "0 {:.0} B start {:.1} {:.1}", g.now, c0[1].0 / area0[1], c0[1].1 / area0[1]).unwrap();
    g.acct_start(&[a.clone(), b.clone()]);
    let mut e = 0usize;
    let mut prev_epoch_t = f64::NEG_INFINITY;
    g.run_with(|g| {
        let k = (g.now / EPOCH_MYR).round();
        if (g.now - k * EPOCH_MYR).abs() > 1e-6 || g.now < -(EPOCHS as f64) * EPOCH_MYR - 1e-6 || (g.now - prev_epoch_t).abs() < 1e-6 {
            return;
        }
        prev_epoch_t = g.now;
        let spin = g.now < -(EPOCHS as f64) * EPOCH_MYR + 1e-6;
        if !spin { e += 1; }
        let (cur, acc) = g.acct_drain().unwrap();
        for (i, name) in ["A", "B"].iter().enumerate() {
            writeln!(f, "{e} {:.0} {name} now {:.1} {:.1}", g.now, cur[i].0 as f64 / area0[i], cur[i].1 as f64 / area0[i]).unwrap();
            for (&(ci, what), &(dc, ds)) in &acc.net {
                if ci == i { writeln!(f, "{e} {:.0} {name} {what} {:.2} {:.2}", g.now, dc as f64 / area0[i], ds as f64 / area0[i]).unwrap(); }
            }
            for (&(ci, what), &v) in &acc.gross {
                if ci == i { writeln!(f, "{e} {:.0} {name} {what} {:.2} 0", g.now, v as f64 / area0[i]).unwrap(); }
            }
        }
        f.flush().unwrap();
    });
}
