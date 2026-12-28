use super::*;
use std::sync::{Mutex, MutexGuard, OnceLock};

/// One heavy realm at a time in this module (as the realm's own tests).
fn heavy() -> MutexGuard<'static, ()> {
    static L: Mutex<()> = Mutex::new(());
    L.lock().unwrap_or_else(|e| e.into_inner())
}

fn played(set: &Settings) -> Realm {
    let w = Arc::new(World::of_seed(22, set));
    let mut r = Realm::new(w, set).expect("the realm");
    r.run().expect("the epochs");
    r
}

/// REALM IRON v4: `played` on the OLD globe's record of seed 22 (`fixtures/seed22-n64-old-globe.txt`: a continental parcel with a footprint at every ground). The kept
/// record is the default globe's now, whose parcel stands in the sea until -260 Myr (no continental footprint at grounds 1-11), and the tests of the globe's
/// hold on the ground read the record they were written on, every assert as it was.
fn played_on_the_old_globe(set: &Settings) -> Realm {
    let d = Arc::new(crate::world::chem::realm_globe::Drive::parse(include_str!("fixtures/seed22-n64-old-globe.txt")).expect("the old globe's record parses"));
    let w = Arc::new(World::of_seed_on(22, set, Some(d)));
    let mut r = Realm::new(w, set).expect("the realm");
    r.run().expect("the epochs");
    r
}

/// Seed 22 at N = 32 with ONE GROUND on, played once.
fn n32_on() -> &'static Realm {
    static R: OnceLock<Realm> = OnceLock::new();
    R.get_or_init(|| played(&Settings { grid_n: 32, one_ground: true, ..Settings::default() }))
}

fn print_rows(r: &Realm, tag: &str) {
    for s in &r.steer_rows {
        println!(
            "[one ground {tag}] ground {:2}: share {:.3}; free ground misses rms {:7.1} max {:7.1} m; field {:7.1}..{:7.1} m (bound {:.1}), grad {:.3e} (bound {:.3e}), curv {:.3e} (bound {:.3e}), held curv/grad/amp {:?} rate {}; realized max {:6.1} m (bound {DT_AMP_WL_M}); |rate| p50 {:.4} p90 {:.4} max {:.4} mm/yr, over {} cols (rough {:.1} m); left of the share rms {:.1} m, of the target rms {:.1} max {:.1} m",
            s.t, s.share, s.miss_rms_m, s.miss_max_m, s.field_min_m, s.field_max_m, s.bounds.0, s.grad, s.bounds.1, s.curv, s.bounds.2, s.held, s.rate_held, s.realized_max_m, s.rate_p50_mm_yr, s.rate_p90_mm_yr, s.rate_max_mm_yr, s.over_rate, s.step_rough_m, s.left_share_rms_m, s.left_rms_m, s.left_max_m
        );
    }
    if let Some((agree, n, rms, rms_land, worst)) = r.one_ground_fit() {
        println!("[one ground {tag}] end ground against the settings': land/sea agree {agree} of {n} ({:.3} %), height rms {rms:.2} m (land in both {rms_land:.2} m), worst {worst:.0} m", 100.0 * agree as f64 / n as f64);
    }
}

/// The field of every steered ground is within its sources: |F| under the amplitude, its gradient and second derivatives under Bernstein's bounds of a
/// field band-limited at 10^3 km, the mantle-flow term it realizes under [H16]'s ±1 km (water-loaded; 1 % for the plate's bending of a smooth load) and its
/// rate under Hollyday's 0.1 mm/yr (5 %: the rate is held on the dry lift, the realized one has the water's answer and the plate's in it).
fn check_bounds(r: &Realm) {
    for s in &r.steer_rows {
        let (a, g, k) = s.bounds;
        assert!(s.field_min_m >= -a - 1.0e-6 && s.field_max_m <= a + 1.0e-6, "ground {}: field {}..{} past {a}", s.t, s.field_min_m, s.field_max_m);
        assert!(s.grad <= g * (1.0 + 1.0e-9), "ground {}: gradient {} past {g}", s.t, s.grad);
        assert!(s.curv <= k * (1.0 + 1.0e-9), "ground {}: second derivative {} past {k}", s.t, s.curv);
        assert!(s.realized_max_m <= 1.01 * DT_AMP_WL_M, "ground {}: the mantle-flow term reaches {} m", s.t, s.realized_max_m);
        assert!(s.rate_max_mm_yr <= 1.05 * DT_RATE_MAX_MM_YR, "ground {}: rate {} mm/yr", s.t, s.rate_max_mm_yr);
        assert_eq!(s.realized_m.len(), r.cols.len());
    }
}

/// ONE GROUND ON (N = 32, seed 22): the mantle's flow acts on the last `one_ground_epochs` grounds only (the grounds before are the off run's, bit for
/// bit), within its sources (`check_bounds`); the book is exact in every epoch and so is the ground water (the epoch played on the steered ground
/// balances to 1e-6 and converges, as every epoch of the realm must); the end ground is nearer the settings' than the realm's own (what the field
/// could not reach is printed, not asserted: the lane's bars are reported).
#[test]
fn n32_one_ground_moves_by_a_sourced_mantle_flow_and_keeps_the_books() {
    let _g = heavy();
    let r = n32_on();
    print_rows(r, "n32");
    assert_eq!(r.rows.len(), EPOCHS);
    for row in &r.rows {
        assert!(row.book_ok, "the book broke at epoch {}", row.t);
        let w = &row.water;
        assert!(w.imbalance.abs() < 1.0e-6, "epoch {}: the water does not balance ({:e})", row.t, w.imbalance);
        assert!(w.converged, "epoch {}: the water did not converge", row.t);
    }
    assert!(r.book().unwrap().same(&r.book0).is_ok(), "the final book differs from the first");
    let k = r.set.one_ground_epochs;
    assert_eq!(r.steer_rows.len(), k, "one row per steered ground");
    assert_eq!(r.steer_rows.last().unwrap().t, EPOCHS);
    check_bounds(r);
    // the grounds the field did not touch are the realm's own
    let off = played(&Settings { grid_n: 32, one_ground: false, ..Settings::default() });
    for t in 0..=EPOCHS - k {
        assert_eq!(r.height[t], off.height[t], "ground {t} is not the realm's own");
        assert_eq!(r.elev[t], off.elev[t], "ground {t}: the columns' elevations");
    }
    assert!(off.steer_rows.is_empty() && off.steer_m.iter().all(|&s| s == 0.0) && off.world.ground_target.is_none(), "off: no steering");
    // the field helps: the end ground's miss of the target over the columns is under the realm's own
    let tgt = r.steer_target();
    let miss = |x: &Realm| (tgt.iter().enumerate().map(|(c, t)| (t - x.elev[EPOCHS][c]).powi(2)).sum::<f64>() / tgt.len() as f64).sqrt();
    let (m_on, m_off) = (miss(r), miss(&off));
    println!("[one ground n32] the columns' end miss of the target: rms {m_on:.1} m on, {m_off:.1} m off");
    assert!(m_on < m_off, "the field does not bring the ground nearer: {m_on} against {m_off}");
}

/// ONE GROUND with ONE HISTORY (both switches on, N = 32): the history plays the globe's sites, the field keeps its bounds, and the book is exact.
#[test]
fn n32_one_ground_and_the_globe_together() {
    let _g = heavy();
    let set = Settings { grid_n: 32, one_ground: true, globe: true, ..Settings::default() };
    let r = played_on_the_old_globe(&set);
    assert!(r.world.drive.is_some(), "the globe drives seed 22");
    print_rows(&r, "n32 + globe");
    for row in &r.rows {
        assert!(row.book_ok, "the book broke at epoch {}", row.t);
    }
    assert_eq!(r.steer_rows.len(), set.one_ground_epochs);
    check_bounds(&r);
    // the globe's hold acted on the ground without the field in the unsteered grounds: its continental mean there is the globe's
    let d = r.world.drive.clone().unwrap();
    let cont: Vec<usize> = (0..r.cols.len()).filter(|&c| r.cols[c].crust != Crust::Ocean).collect();
    for kk in 1..=EPOCHS - set.one_ground_epochs {
        let mean = cont.iter().map(|&c| r.elev[kk][c]).sum::<f64>() / cont.len() as f64;
        assert!((mean - d.spots[kk].foot_cont_m).abs() <= 1.0, "ground {kk}: {mean} against the globe's {}", d.spots[kk].foot_cont_m);
    }
}

/// The schedule: the share of the miss each steered ground is to close is 1 / (the steered grounds left), the end's 1; off (explicitly), none.
#[test]
fn the_steering_schedule_spreads_the_miss_evenly_and_ends_whole() {
    let set = Settings { grid_n: 32, one_ground: true, one_ground_epochs: 3, ..Settings::default() };
    let mut w = World::of_seed(22, &Settings { one_ground: false, ..Settings::default() });
    w.ground_target = Some(Arc::new(GroundTarget { height: vec![0; N], sea: vec![true; N] }));
    let r = Realm::new(Arc::new(w), &set).unwrap();
    assert_eq!(r.steer_share(EPOCHS - 3), None);
    assert_eq!(r.steer_share(EPOCHS - 2), Some(1.0 / 3.0));
    assert_eq!(r.steer_share(EPOCHS - 1), Some(0.5));
    assert_eq!(r.steer_share(EPOCHS), Some(1.0));
    let off_set = Settings { grid_n: 32, one_ground: false, ..Settings::default() };
    let off = Realm::new(Arc::new(World::of_seed(22, &off_set)), &off_set).unwrap();
    assert_eq!(off.steer_share(EPOCHS), None);
}

/// The projection onto the sources' field: a field the bounds allow comes back as it went in (a quadratic within them, to rounding); a rough one
/// comes back within every bound, and nearer the asked field than nothing.
#[test]
fn the_field_is_the_nearest_the_sources_allow() {
    let (hx, hy) = (120_000.0, 88_000.0);
    let pts: Vec<(f64, f64)> = (0..30).flat_map(|i| (0..22).map(move |j| (-hx + 4000.0 + 8000.0 * i as f64, -hy + 4000.0 + 8000.0 * j as f64))).collect();
    let w = vec![1.0; pts.len()];
    let b = dt_bounds(3300.0);
    let (a, g, k) = b;
    assert!((a - 1000.0 * (3300.0 - 1030.0) / 3300.0).abs() < 1e-9);
    // within the bounds: a gentle tilt and bowl
    let q0 = Quad { c: [100.0, 0.3 * g, -0.2 * g, 0.1 * k, 0.05 * k, -0.1 * k] };
    let want: Vec<f64> = pts.iter().map(|&(x, y)| q0.at(x, y)).collect();
    let (q, held) = dt_project(&pts, &want, &w, hx, hy, b);
    assert_eq!(held, [false; 3]);
    for (p, v) in pts.iter().zip(&want) {
        assert!((q.at(p.0, p.1) - v).abs() < 1e-6);
    }
    // rough: a 2 km plateau in one corner over a -1 km floor
    let want: Vec<f64> = pts.iter().map(|&(x, y)| if x > 40_000.0 && y < -20_000.0 { 2000.0 } else { -1000.0 + 10.0 * (x * 0.37e-3).sin() }).collect();
    let (q, held) = dt_project(&pts, &want, &w, hx, hy, b);
    println!("rough: held {held:?}, grad {:.3e} of {g:.3e}, curv {:.3e} of {k:.3e}", q.grad_max(hx, hy), q.curv());
    assert!(held.iter().any(|&h| h));
    assert!(q.curv() <= k * (1.0 + 1e-9) && q.grad_max(hx, hy) <= g * (1.0 + 1e-9));
    for &(x, y) in pts.iter().chain([(-hx, -hy), (hx, hy), (-hx, hy), (hx, -hy)].iter()) {
        assert!(q.at(x, y).abs() <= a + 1e-6);
    }
    let ss = |f: &dyn Fn(usize) -> f64| (0..pts.len()).map(|i| (want[i] - f(i)).powi(2)).sum::<f64>();
    assert!(ss(&|i| q.at(pts[i].0, pts[i].1)) < ss(&|_| 0.0));
}

/// The field is a load the plate carries, not a shift of the reference: laid alike on a window of sea floors it lifts each by `F rho_m / (rho_m - rho_w)`
/// (the water's answer), on dry columns by `F`; a field of nothing is the old isostasy bit for bit.
#[test]
fn the_field_is_a_load_the_plate_carries() {
    let rho_m = 3300.0;
    let set = GroundSet { block_m: 8000.0, rho_m, rho_w: RHO_SEA, g: 9.81, sea_m: 0.0, flexure: true };
    let mk = |z: f64, f: f64| -> Vec<GroundCol> {
        (0..25).map(|i| GroundCol { at_m: (8000.0 * (i % 5) as f64, 8000.0 * (i / 5) as f64), z_ref_m: z, water_ref_m: (-z).max(0.0), te_m: 20_000.0, rho_infill: if z < 0.0 { RHO_SEA } else { 2700.0 }, dm_dyn_kg_m2: -rho_m * f, ..GroundCol::default() }).collect()
    };
    for (z, want) in [(-3000.0, 100.0 * rho_m / (rho_m - RHO_SEA)), (500.0, 100.0)] {
        let g0 = isostasy(&mk(z, 0.0), &set);
        let g1 = isostasy(&mk(z, 100.0), &set);
        for i in 0..25 {
            assert!((g1.z_m[i] - g0.z_m[i] - want).abs() < 1e-3, "z {z}: rose {} not {want}", g1.z_m[i] - g0.z_m[i]);
        }
    }
    let mut tagged: Vec<GroundCol> = mk(-3000.0, 0.0);
    tagged[3].dm_surf_kg_m2 = 1234.5;
    let mut tagged0 = tagged.clone();
    for g in tagged0.iter_mut() {
        g.dm_dyn_kg_m2 = 0.0;
    }
    assert_eq!(isostasy(&tagged, &set).z_m, isostasy(&tagged0, &set).z_m);
}

/// The target is the settings' map: a sea cell at most at the sea's 0, a land cell its height.
#[test]
fn the_target_is_the_sealed_settings_map() {
    let s = crate::world::settings::Settings::of(22);
    let t = GroundTarget::of_settings(&s);
    assert_eq!(t.height.len(), N);
    let mut land_low = 0;
    for (i, c) in s.cells.iter().enumerate() {
        if t.sea[i] {
            assert!(t.height[i] <= 0 && t.height[i] == c.height.min(0));
        } else {
            assert_eq!(t.height[i], c.height);
            land_low += usize::from(c.height <= 0);
        }
    }
    println!("settings land cells at or under the sea's level (the realm counts them sea): {land_low}");
}

/// ONE GROUND's caves: CAVES v4's layout (`cave_mature::genesis::v4_world`) on the one ground bake (`makeup::bake_path_og`) and, for the before, on the WATER
/// TABLE v2 bake CAVES v4 ran on (`strata-wt2-22-n8.bin`): dry, flooded and dry walkable km (CAVES v4's counts: walkable = 1 m wide and 2 m floor to crown),
/// the stand at birth (`Maturity::audit`), and every piece written to `target/planet-cache/oneground/caves-<tag>.tsv` (x0 y0 x1 y1 m, karst 1 / other 0, state:
/// 2 dry walkable, 1 dry, 0 flooded, 3 the table through it) for the pictures. Slow (two worlds of caves).
#[test]
#[ignore]
fn caves_v4_on_the_one_ground_bake() {
    use crate::world::cave_mature::{genesis, Maturity, Params};
    use crate::world::makeup::{Bake, Makeup};
    use crate::world::voxel::Spec;
    let s = crate::world::settings::Settings::of(22);
    let which: Vec<(&str, std::path::PathBuf)> = match std::env::var("OG_CAVES").ok().as_deref() {
        Some("og") => vec![("og", crate::world::makeup::bake_path_og(22, 8))],
        Some("wt2") => vec![("wt2", crate::world::makeup::bake_path_wt2(22, 8))],
        _ => vec![("og", crate::world::makeup::bake_path_og(22, 8)), ("wt2", crate::world::makeup::bake_path_wt2(22, 8))],
    };
    for (tag, path) in which {
        let Some(b) = std::fs::read(&path).ok().and_then(|x| Bake::from_bytes(&x)) else {
            println!("SKIPPED {tag}: no bake at {}", path.display());
            continue;
        };
        let t0 = std::time::Instant::now();
        let m = Maturity::new(Arc::new(Makeup::of_bake(b)), &s, Params::default());
        let w = genesis::v4_world(&s, Spec::default(), &m, &genesis::Opts { threads: 10, ..genesis::Opts::default() });
        let g = &w.genesis.tally;
        let a = m.audit(&w.voxels, 1, 10);
        let tt = &a.total;
        let stand = (tt.stands_flat + tt.arch_in_crown) as f64 / tt.pieces.max(1) as f64;
        let n_karst = w.genesis.passages.len();
        let (mut dry, mut wet, mut part, mut walk) = ([0.0f64; 2], [0.0f64; 2], [0.0f64; 2], [0.0f64; 2]);
        let mut out = String::from("x0\ty0\tx1\ty1\tkarst\tstate\n");
        for (i, p) in w.voxels.caves.iter().enumerate() {
            let k = usize::from(i >= n_karst);
            for sg in &p.segs {
                let l = sg.len_m() / 1000.0;
                let st = if sg.dry() {
                    dry[k] += l;
                    if sg.w >= 1.0 && sg.h + sg.arch + sg.canyon >= 2.0 {
                        walk[k] += l;
                        2
                    } else {
                        1
                    }
                } else if sg.wet() {
                    wet[k] += l;
                    0
                } else {
                    part[k] += l;
                    3
                };
                out += &format!("{:.0}\t{:.0}\t{:.0}\t{:.0}\t{}\t{st}\n", sg.a[0], sg.a[1], sg.b[0], sg.b[1], 1 - k);
            }
        }
        std::fs::create_dir_all("target/planet-cache/oneground").unwrap();
        std::fs::write(format!("target/planet-cache/oneground/caves-{tag}.tsv"), out).unwrap();
        println!("[og caves {tag}] {:.0} s: {} networks, longest {:.1} km, laid {:.0} km; inputs {:?} captured {:?}; stand at birth {:.3} % of {} dry pieces", t0.elapsed().as_secs_f64(), g.networks, g.longest_m / 1000.0, g.laid_m / 1000.0, g.inputs, g.captured, 100.0 * stand, tt.pieces);
        for (k, name) in ["karst (genesis)", "other caves"].iter().enumerate() {
            println!("[og caves {tag}] {name}: dry {:.0} km, flooded {:.0} km, the table through it {:.0} km; dry and walkable {:.0} km", dry[k], wet[k], part[k], walk[k]);
        }
    }
}

/// DIAGNOSIS (ONE GROUND v2, step 1): seed 22 at N = 32, switch on: the steered grounds' rows and every epoch's water row (imbalance, converged,
/// rounds, Krylov iterations, seconds).
#[test]
#[ignore]
fn diag_the_water_of_the_steered_grounds() {
    let _g = heavy();
    let r = n32_on();
    print_rows(r, "diag");
    for (t, row) in r.rows.iter().enumerate() {
        let w = &row.water;
        println!("[og diag] epoch {t:2}: imbalance {:+.3e} converged {} outer {} cg {} secs {:.1}", w.imbalance, w.converged, w.outer, w.cg, r.water_secs.get(t).copied().unwrap_or(f64::NAN));
    }
}

/// THE CLOCK'S PREMISE ON THE STEERED GROUND (for the restatement of `n32_the_clock_leaves_a_realm_with_no_land_plume_at_the_end_exactly_as_it_was`):
/// seed 22 at N = 32 with ONE GROUND on, played with the clock on and off; prints, for the last epoch, the limestone the karst pass found and the
/// plume lava the clock's window laid, with ONE GROUND off as the reference, and the first place the two rows differ.
#[test]
#[ignore]
fn diag_the_clocks_premise_on_the_steered_ground() {
    let _g = heavy();
    let strip = |row: &EpochRow| {
        let mut x = row.clone();
        x.secs = [0.0; 6];
        x.pan_secs = 0.0;
        x.karst.secs = 0.0;
        x.tubes.secs = 0.0;
        x.one_water.secs = 0.0;
        x.river.secs = 0.0;
        x.magma.arc_secs = 0.0;
        x.magma.an_secs = 0.0;
        x.magma.arc_keys_made = 0;
        x.magma.an_keys_made = 0;
        format!("{x:?}")
    };
    for og in [false, true] {
        let mut set = Settings { grid_n: 32, one_ground: og, ..Settings::default() };
        let on = played(&set);
        set.clock.on = false;
        let off = played(&set);
        let t = EPOCHS - 1;
        let (k_on, k_off) = (&on.rows[t].karst, &off.rows[t].karst);
        println!("[og clock] one_ground {og}: last epoch limestone columns {} (clock off {}), hosts {} ({}), host m {:.1} ({:.1}), levels {} ({}); tubes window lava columns {} ({})", k_on.limestone_cols, k_off.limestone_cols, k_on.hosts, k_off.hosts, k_on.host_m, k_off.host_m, k_on.levels, k_off.levels, on.rows[t].tubes.window_cols, off.rows[t].tubes.window_cols);
        for tt in 0..EPOCHS {
            let (a, b) = (strip(&on.rows[tt]), strip(&off.rows[tt]));
            if a != b {
                let i = a.bytes().zip(b.bytes()).position(|(x, y)| x != y).unwrap_or(0);
                let lo = a[..i].rfind(", ").map_or(0, |p| p);
                println!("[og clock] one_ground {og}: epoch {tt} differs at ...{}... vs ...{}...", &a[lo..(i + 80).min(a.len())], &b[lo..(i + 80).min(b.len())]);
            }
        }
    }
}

/// THE BARS AT N = 8 (seed 22, switch on): prints the steered grounds' rows, the end fit, the field's smoothness against the target's (rms of
/// neighbouring columns' differences), the NE plateau's columns (x >= 176 km, y <= 80 km: target, end elevation, mantle-flow term, miss left), and
/// writes for the pictures `$TMPDIR/oneground2/og2-n8-end-ground.tsv` (x y height) and `og2-n8-cols.tsv` (c x y crust field realized target elev).
#[test]
#[ignore]
fn bars_n8_one_ground() {
    let _g = heavy();
    let t0 = std::time::Instant::now();
    let r = played(&Settings { grid_n: 8, one_ground: true, ..Settings::default() });
    println!("[og2 n8] played in {:.0} s", t0.elapsed().as_secs_f64());
    print_rows(&r, "n8");
    for row in &r.rows {
        assert!(row.book_ok, "the book broke at epoch {}", row.t);
        println!("[og2 n8] epoch {:2}: water imbalance {:+.3e} converged {} outer {}", row.t, row.water.imbalance, row.water.converged, row.water.outer);
    }
    assert!(r.book().unwrap().same(&r.book0).is_ok());
    check_bounds(&r);
    let tgt = r.steer_target();
    let nx = (W / 8) as usize;
    let n = r.cols.len();
    let rough = |v: &dyn Fn(usize) -> f64| {
        let (mut s, mut k) = (0.0f64, 0usize);
        for c in 0..n {
            if c % nx + 1 < nx && c + 1 < n {
                s += (v(c) - v(c + 1)).powi(2);
                k += 1;
            }
            if c + nx < n {
                s += (v(c) - v(c + nx)).powi(2);
                k += 1;
            }
        }
        (s / k.max(1) as f64).sqrt()
    };
    let end = r.steer_rows.last().unwrap();
    println!("[og2 n8] smoothness (rms of neighbouring columns' differences): the mantle-flow term {:.1} m, the target {:.1} m, the miss the free ground had {:.1} m", rough(&|c| end.realized_m[c]), rough(&|c| tgt[c]), rough(&|c| tgt[c] - (r.elev[EPOCHS][c] - end.realized_m[c])));
    let mut ne = Vec::new();
    for c in 0..n {
        let (x, y) = r.cols[c].at;
        if x >= 176 && y <= 80 {
            ne.push(c);
            println!("[og2 n8] NE ({x:3},{y:3}) {:?}: target {:6.0} end {:7.0} mantle {:6.0} left {:7.0} m", r.cols[c].crust, tgt[c], r.elev[EPOCHS][c], end.realized_m[c], tgt[c] - r.elev[EPOCHS][c]);
        }
    }
    let left_ne: Vec<f64> = ne.iter().map(|&c| tgt[c] - r.elev[EPOCHS][c]).collect();
    println!("[og2 n8] NE plateau: {} columns, miss left mean {:.0} m, largest {:.0} m", ne.len(), left_ne.iter().sum::<f64>() / ne.len().max(1) as f64, left_ne.iter().fold(0.0f64, |a, b| a.max(*b)));
    let dir = std::path::PathBuf::from(std::env::var("TMPDIR").unwrap_or("target/planet-cache".into())).join("oneground2");
    std::fs::create_dir_all(&dir).unwrap();
    let mut s = String::from("x\ty\theight\n");
    for (i, v) in r.height[EPOCHS].iter().enumerate() {
        s += &format!("{}\t{}\t{v}\n", i as i32 % W, i as i32 / W);
    }
    std::fs::write(dir.join("og2-n8-end-ground.tsv"), s).unwrap();
    let mut s = String::from("c\tx\ty\tcrust\tfield_m\trealized_m\ttarget_m\telev_m\n");
    for (c, col) in r.cols.iter().enumerate() {
        s += &format!("{c}\t{}\t{}\t{:?}\t{:.3}\t{:.3}\t{:.1}\t{:.3}\n", col.at.0, col.at.1, col.crust, r.steer_m[c], end.realized_m[c], tgt[c], r.elev[EPOCHS][c]);
    }
    std::fs::write(dir.join("og2-n8-cols.tsv"), s).unwrap();
    println!("[og2 n8] written to {}", dir.display());
}

/// THE NE PLATEAU AND THE GLOBE (the lead's question of 12-03, from MANTLE PLUMES: the no-plume globe stands its NE-corner cell at 2053 m against
/// 16 m at the map's centre): seed 22 at N = 32 with ONE HISTORY (`Settings::globe`) off and on, ONE GROUND off and on; prints, for the NE plateau's
/// columns (x >= 176 km, y <= 80 km) and for the rest, the mean target, the mean end elevation and the rms miss, and the end fit.
#[test]
#[ignore]
fn diag_the_ne_plateau_with_the_globe() {
    let _g = heavy();
    for (globe, og) in [(false, false), (true, false), (false, true), (true, true)] {
        let r = played(&Settings { grid_n: 32, globe, one_ground: og, ..Settings::default() });
        let tg = GroundTarget::of_settings(&crate::world::settings::Settings::of(22));
        let tgt: Vec<f64> = r.cols.iter().map(|c| f64::from(tg.height[c.cell])).collect();
        let (mut ne, mut rest) = (Vec::new(), Vec::new());
        for c in 0..r.cols.len() {
            let (x, y) = r.cols[c].at;
            if x >= 176 && y <= 80 { ne.push(c) } else { rest.push(c) }
        }
        let st = |v: &[usize]| {
            let n = v.len().max(1) as f64;
            let mt = v.iter().map(|&c| tgt[c]).sum::<f64>() / n;
            let me = v.iter().map(|&c| r.elev[EPOCHS][c]).sum::<f64>() / n;
            let rms = (v.iter().map(|&c| (tgt[c] - r.elev[EPOCHS][c]).powi(2)).sum::<f64>() / n).sqrt();
            (v.len(), mt, me, rms)
        };
        let (a, b) = (st(&ne), st(&rest));
        println!("[og ne] globe {globe} one_ground {og} (drive {}): NE {} cols target mean {:.0} end mean {:.0} miss rms {:.0} m; rest {} cols target mean {:.0} end mean {:.0} miss rms {:.0} m; globe_off {:.0} m", r.world.drive.is_some(), a.0, a.1, a.2, a.3, b.0, b.1, b.2, b.3, r.globe_off_m);
        for &c in &ne {
            println!("[og ne]   globe {globe} og {og} ({:3},{:3}) {:?}: target {:6.0} end {:7.0}", r.cols[c].at.0, r.cols[c].at.1, r.cols[c].crust, tgt[c], r.elev[EPOCHS][c]);
        }
    }
}

/// HOW MANY STEERED GROUNDS (judgment `one_ground_epochs`): seed 22 at N = 32, off and with 1, 2 and 3 steered grounds; prints the columns' end miss
/// of the target (rms), the end fit and the steered rows.
#[test]
#[ignore]
fn diag_how_many_steered_grounds() {
    let _g = heavy();
    let off = played(&Settings { grid_n: 32, one_ground: false, ..Settings::default() });
    let tg = GroundTarget::of_settings(&crate::world::settings::Settings::of(22));
    let tgt: Vec<f64> = off.cols.iter().map(|c| f64::from(tg.height[c.cell])).collect();
    let miss = |x: &Realm| (tgt.iter().enumerate().map(|(c, t)| (t - x.elev[EPOCHS][c]).powi(2)).sum::<f64>() / tgt.len() as f64).sqrt();
    println!("[og k] off: columns' end miss rms {:.1} m", miss(&off));
    for k in [1usize, 2, 3] {
        let r = played(&Settings { grid_n: 32, one_ground: true, one_ground_epochs: k, ..Settings::default() });
        print_rows(&r, &format!("k{k}"));
        println!("[og k] {k} steered grounds: columns' end miss rms {:.1} m (off {:.1})", miss(&r), miss(&off));
    }
}

// --- THE GLOBE'S CRUST (ONE GROUND v3) ---

/// Makes the kept record (`GlobeCrust::live`, ~5 min at n = 64): writes it to `$TMPDIR/oneground3/seed22-n64-crust.txt`, to be copied over
/// `src/world/chem/realm_ground/seed22-n64-crust.txt` by hand.
#[test]
#[ignore]
fn make_the_globe_crust_record() {
    let gc = GlobeCrust::live(22, 64);
    let dir = std::path::PathBuf::from(std::env::var("TMPDIR").unwrap_or("target/planet-cache".into())).join("oneground3");
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("seed22-n64-crust.txt"), gc.record_text()).unwrap();
    println!("[og3] parcel {} turn at the start {:.2} deg; written to {}", gc.parcel, gc.turn_deg, dir.display());
}

/// The kept record is the globe's (a live run, ~5 min): the same text to the digit.
#[test]
#[ignore]
fn the_kept_crust_record_is_the_globes() {
    let kept = GlobeCrust::kept(22).expect("a kept record for seed 22");
    let live = GlobeCrust::live(22, kept.n);
    assert_eq!(live.record_text(), kept.record_text());
}

/// THE CAUSE, as the record and the old geology say it (seed 22): the old geology's plate under the NE quarter (x >= 176, y <= 80 km) is sea
/// floor, the globe's crust there is continent at every one of the 25 grounds, and under the whole map at the present.
#[test]
fn the_realms_ne_sea_floor_is_the_old_geologys_plate_where_the_globe_has_continent() {
    let gc = GlobeCrust::kept(22).expect("a kept record for seed 22");
    assert_eq!(gc.parcel, 8968, "the realm's parcel (ONE HISTORY's record)");
    let ne: Vec<usize> = (0..CRUST_GW * CRUST_GH).filter(|&r| (r % CRUST_GW) as i32 * CRUST_STEP_KM >= 176 && (r / CRUST_GW) as i32 * CRUST_STEP_KM <= 80).collect();
    for (k, kind) in gc.kind.iter().enumerate() {
        assert!(ne.iter().all(|&r| kind[r] == 1), "ground {k}: the globe has sea floor in the NE");
    }
    assert!(gc.kind[EPOCHS].iter().all(|&x| x == 1), "the globe's present crust under the map is continent");
    let w = World::of_seed(22, &Settings::default());
    let ocean_ne = (0..=80).flat_map(|y| (176..W).map(move |x| (y * W + x) as usize)).filter(|&i| w.plate_crust[usize::from(w.plate[i])] == Crust::Ocean).count();
    println!("[og3] NE cells on the old geology's sea-floor plate: {ocean_ne} of {}", 81 * 64);
    assert!(ocean_ne > 81 * 64 * 9 / 10, "the old geology's NE is its sea-floor plate");
}

/// THE GLOBE'S CRUST on and off (seed 22, the world only): off, the world is the one without the switch, field for field; on, every plate
/// is continent (the globe's present kind), no seam has a downgoing plate, no ridge; the start ground at the globe's scale (its window
/// quadratic) is the globe's continental field, the old map's continental relief within it kept (to the metre's rounding), the old sea-floor
/// plate without any; the later maps are the old geology's.
#[test]
fn the_globes_crust_lays_the_plates_kinds_and_their_start() {
    let off = World::of_seed(22, &Settings::default());
    let off2 = World::of_seed(22, &Settings { globe_crust: false, ..Settings::default() });
    assert_eq!(off.plate_crust, off2.plate_crust);
    assert_eq!(off.above, off2.above);
    assert_eq!(off.site, off2.site);
    let on = World::of_seed(22, &Settings { globe_crust: true, ..Settings::default() });
    let gc = GlobeCrust::kept(22).unwrap();
    assert!(on.plate_crust.iter().all(|&c| c != Crust::Ocean), "every plate is continent: {:?}", on.plate_crust);
    for (p, (a, b)) in off.plate_crust.iter().zip(&on.plate_crust).enumerate() {
        if *a != Crust::Ocean {
            assert_eq!(a, b, "plate {p} kept its own kind");
        }
    }
    assert!(on.seams.iter().all(|s| s.4 == [None, None]), "no plate goes under");
    assert!(on.trench_km.iter().all(|&k| k == 0.0));
    for t in 0..EPOCHS {
        assert!(on.site[t].iter().all(|&s| s != 0), "epoch {t}: a ridge on continent");
    }
    assert_eq!(on.above[1..], off.above[1..]);
    let xy = |i: usize| ((f64::from(i as i32 % W) + 0.5) * 1000.0 - f64::from(W) * 500.0, (f64::from(i as i32 / W) + 0.5) * 1000.0 - f64::from(H) * 500.0);
    let pts: Vec<(f64, f64)> = (0..N).map(xy).collect();
    let all = vec![true; N];
    let glob: Vec<f64> = (0..N).map(|i| gc.cell_h_at(0, i as i32 % W, i as i32 / W)).collect();
    let q_g = window_quad(&pts, &glob, &glob.iter().map(|v| v.is_finite()).collect::<Vec<_>>()).unwrap();
    let on0: Vec<f64> = on.above[0].iter().map(|&v| f64::from(v)).collect();
    let q_on = window_quad(&pts, &on0, &all).unwrap();
    let worst = pts.iter().map(|&(x, y)| (q_on.at(x, y) - q_g.at(x, y)).abs()).fold(0.0f64, f64::max);
    println!("[og3] the start ground's window quadratic against the globe's: worst {worst:.2} m");
    assert!(worst < 1.0, "the start ground at the globe's scale is not the globe's: {worst} m");
    let kept: Vec<bool> = (0..N).map(|i| off.plate_crust[usize::from(off.plate[i])] != Crust::Ocean).collect();
    let off0: Vec<f64> = off.above[0].iter().map(|&v| f64::from(v)).collect();
    let q_o = window_quad(&pts, &off0, &kept).unwrap();
    for i in 0..N {
        let (x, y) = pts[i];
        let within_on = on0[i] - q_g.at(x, y);
        let within_off = if kept[i] { off0[i] - q_o.at(x, y) } else { 0.0 };
        assert!((within_on - within_off).abs() <= 0.5 + 1e-6, "cell {i}: relief within {within_on} against {within_off}");
    }
    let ne: Vec<f64> = (0..=80).flat_map(|y| (176..W).map(move |x| (x, y))).map(|(x, y)| on0[(y * W + x) as usize]).collect();
    println!("[og3] the NE quarter starts at mean {:.0} m (off: the old map's sea floor)", ne.iter().sum::<f64>() / ne.len() as f64);
}

/// THE GLOBE'S CRUST with ONE GROUND (N = 32, seed 22): the book is exact in every epoch, the ground water balances and converges, every column
/// is continent, and the NE quarter's end ground is nearer the settings' than without it.
#[test]
fn n32_globe_crust_keeps_the_books_and_lifts_the_ne() {
    let _g = heavy();
    let r = played(&Settings { grid_n: 32, one_ground: true, globe_crust: true, ..Settings::default() });
    print_rows(&r, "n32 globe crust");
    for (_, gn, row) in crust_rows().lock().unwrap().iter().filter(|x| x.1 == 32) {
        println!("[og3 hold n{gn}] {row:?}");
    }
    for row in &r.rows {
        assert!(row.book_ok, "the book broke at epoch {}", row.t);
        assert!(row.water.imbalance.abs() < 1.0e-6, "epoch {}: the water does not balance ({:e})", row.t, row.water.imbalance);
        assert!(row.water.converged, "epoch {}: the water did not converge", row.t);
    }
    assert!(r.book().unwrap().same(&r.book0).is_ok(), "the final book differs from the first");
    assert!(r.cols.iter().all(|c| c.crust != Crust::Ocean));
    check_bounds(&r);
    let off = n32_on();
    let tgt = r.steer_target();
    let ne: Vec<usize> = (0..r.cols.len()).filter(|&c| r.cols[c].at.0 >= 176 && r.cols[c].at.1 <= 80).collect();
    let miss = |x: &Realm, v: &[usize]| (v.iter().map(|&c| (tgt[c] - x.elev[EPOCHS][c]).powi(2)).sum::<f64>() / v.len() as f64).sqrt();
    let all: Vec<usize> = (0..r.cols.len()).collect();
    println!("[og3 n32] NE miss rms {:.0} m (v2 {:.0}); all columns {:.0} m (v2 {:.0})", miss(&r, &ne), miss(off, &ne), miss(&r, &all), miss(off, &all));
    assert!(miss(&r, &ne) < miss(off, &ne), "the NE is not nearer the settings'");
}

/// BARS (ignored; `OG3_N` the grid, default 8): seed 22 with ONE GROUND on, THE GLOBE'S CRUST off and on: the end ground against the settings'
/// (land/sea agreement, rms over all cells, rms over land in both), the columns' miss rms split into its >= 700 km part (the window's best
/// plane and quadratic) and the rest, the NE quarter's mean and largest miss; writes the end grounds and the columns to `$TMPDIR/oneground3`.
#[test]
#[ignore]
fn bars_globe_crust() {
    let _g = heavy();
    let n: i32 = std::env::var("OG3_N").ok().and_then(|v| v.parse().ok()).unwrap_or(8);
    let dir = std::path::PathBuf::from(std::env::var("TMPDIR").unwrap_or("target/planet-cache".into())).join("oneground3");
    std::fs::create_dir_all(&dir).unwrap();
    let arms: Vec<(&str, Settings)> = match std::env::var("OG3_ARMS").as_deref() {
        Ok("on") => vec![("on", Settings { grid_n: n, one_ground: true, globe_crust: true, ..Settings::default() })],
        Ok("main") => vec![
            ("v2", Settings { grid_n: n, one_ground: true, globe_crust: false, ..Settings::default() }),
            ("on", Settings { grid_n: n, one_ground: true, globe_crust: true, ..Settings::default() }),
        ],
        Ok("globe") => vec![
            ("v2-globe", Settings { grid_n: n, one_ground: true, globe: true, globe_crust: false, ..Settings::default() }),
            ("on-globe", Settings { grid_n: n, one_ground: true, globe: true, globe_crust: true, ..Settings::default() }),
        ],
        _ => vec![
            ("v2", Settings { grid_n: n, one_ground: true, globe_crust: false, ..Settings::default() }),
            ("on", Settings { grid_n: n, one_ground: true, globe_crust: true, ..Settings::default() }),
            ("crust-only", Settings { grid_n: n, one_ground: false, globe_crust: true, ..Settings::default() }),
        ],
    };
    let tg = GroundTarget::of_settings(&crate::world::settings::Settings::of(22));
    for (tag, set) in arms {
        let t0 = std::time::Instant::now();
        let r = played(&set);
        let secs = t0.elapsed().as_secs_f64();
        print_rows(&r, &format!("og3 n{n} {tag}"));
        let books = r.rows.iter().all(|row| row.book_ok) && r.book().unwrap().same(&r.book0).is_ok();
        let water = r.rows.iter().map(|row| row.water.imbalance.abs()).fold(0.0f64, f64::max);
        let h = &r.height[EPOCHS];
        let (mut agree, mut s_all, mut s_land, mut n_land) = (0usize, 0.0f64, 0.0f64, 0usize);
        for i in 0..h.len() {
            let land_r = h[i] > 0;
            agree += usize::from(land_r == !tg.sea[i]);
            let dz = f64::from(h[i]) - f64::from(tg.height[i]);
            s_all += dz * dz;
            if land_r && !tg.sea[i] {
                s_land += dz * dz;
                n_land += 1;
            }
        }
        let tgt: Vec<f64> = r.cols.iter().map(|c| f64::from(tg.height[c.cell])).collect();
        let miss: Vec<f64> = (0..r.cols.len()).map(|c| tgt[c] - r.elev[EPOCHS][c]).collect();
        let rms = |v: &[f64]| (v.iter().map(|x| x * x).sum::<f64>() / v.len() as f64).sqrt();
        // the >= 700 km part over a 240 x 176 km window: the least-squares quadratic (a 700 km wave's Taylor polynomial over the window)
        let pts: Vec<(f64, f64)> = r.cols.iter().map(|c| (f64::from(c.at.0) - 120.0, f64::from(c.at.1) - 88.0)).collect();
        let basis = |x: f64, y: f64| [1.0, x / 100.0, y / 100.0, x * x / 1e4, x * y / 1e4, y * y / 1e4];
        let mut a = [[0.0f64; 6]; 6];
        let mut b = [0.0f64; 6];
        for (k, &(x, y)) in pts.iter().enumerate() {
            let f = basis(x, y);
            for i in 0..6 {
                b[i] += f[i] * miss[k];
                for j in 0..6 {
                    a[i][j] += f[i] * f[j];
                }
            }
        }
        // Gauss-Jordan
        for i in 0..6 {
            let piv = a[i][i];
            for j in 0..6 {
                a[i][j] /= piv;
            }
            b[i] /= piv;
            for k in 0..6 {
                if k != i {
                    let f = a[k][i];
                    for j in 0..6 {
                        a[k][j] -= f * a[i][j];
                    }
                    b[k] -= f * b[i];
                }
            }
        }
        let long: Vec<f64> = pts.iter().map(|&(x, y)| basis(x, y).iter().zip(&b).map(|(f, c)| f * c).sum()).collect();
        let short: Vec<f64> = miss.iter().zip(&long).map(|(m, l)| m - l).collect();
        let ne: Vec<usize> = (0..r.cols.len()).filter(|&c| r.cols[c].at.0 >= 176 && r.cols[c].at.1 <= 80).collect();
        let ne_mean = ne.iter().map(|&c| miss[c]).sum::<f64>() / ne.len().max(1) as f64;
        let ne_max = ne.iter().map(|&c| miss[c].abs()).fold(0.0f64, f64::max);
        let ne_cont = ne.iter().filter(|&&c| r.cols[c].crust != Crust::Ocean).count();
        println!(
            "[og3 bars n{n} {tag}] played {secs:.0} s; books {books}; water |imbalance| max {water:.2e}; land/sea agree {:.2} %; height rms {:.0} m; land in both {:.0} m ({n_land} cells); columns' miss rms {:.0} m (>= 700 km part {:.0}, the rest {:.0}); NE {} cols ({ne_cont} continent): miss mean {ne_mean:.0} m, largest |miss| {ne_max:.0} m",
            100.0 * agree as f64 / h.len() as f64,
            (s_all / h.len() as f64).sqrt(),
            (s_land / n_land.max(1) as f64).sqrt(),
            rms(&miss),
            rms(&long),
            rms(&short),
            ne.len()
        );
        let mut s = String::from("x\ty\theight\n");
        for (i, v) in h.iter().enumerate() {
            s += &format!("{}\t{}\t{v}\n", i as i32 % W, i as i32 / W);
        }
        std::fs::write(dir.join(format!("og3-n{n}-{tag}-end-ground.tsv")), s).unwrap();
        let mut s = String::from("c\tx\ty\tcrust\ttarget_m\telev_m\tmantle_m\n");
        for (c, col) in r.cols.iter().enumerate() {
            s += &format!("{c}\t{}\t{}\t{:?}\t{:.1}\t{:.3}\t{:.3}\n", col.at.0, col.at.1, col.crust, tgt[c], r.elev[EPOCHS][c], r.dyn_at(EPOCHS, c));
        }
        std::fs::write(dir.join(format!("og3-n{n}-{tag}-cols.tsv")), s).unwrap();
        // the NE per epoch (the history of its ground)
        for t in [0, 6, 12, 18, EPOCHS] {
            let m = ne.iter().map(|&c| r.elev[t][c]).sum::<f64>() / ne.len().max(1) as f64;
            println!("[og3 bars n{n} {tag}] ground {t:2}: NE mean elevation {m:.0} m");
        }
    }
}
