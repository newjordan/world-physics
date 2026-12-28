use super::*;
use std::sync::{Mutex, MutexGuard, OnceLock};
use std::time::Instant;

// The realm's ground water: the book, the table under the ground, the old realm when it is off, the consumers. Benchmarks are printed, never asserted.
//
// Run: cd target/planet-cache/geolab && CARGO_TARGET_DIR=target/planet-cache/geolab-target-ground cargo test --offline --release --lib chem::realm::ground_water -- --nocapture

fn heavy() -> MutexGuard<'static, ()> {
    static L: Mutex<()> = Mutex::new(());
    L.lock().unwrap_or_else(|e| e.into_inner())
}

fn world_of(seed: u32) -> Arc<World> {
    static W: OnceLock<Mutex<BTreeMap<u32, Arc<World>>>> = OnceLock::new();
    let m = W.get_or_init(|| Mutex::new(BTreeMap::new()));
    let mut g = m.lock().unwrap_or_else(|e| e.into_inner());
    g.entry(seed).or_insert_with(|| Arc::new(World::of_seed(seed, &Settings::default()))).clone()
}

/// The realm at N with the ground water ON (these tests are about it). Since the lead's decision of 11-28 the water is the default: the ground water, the mantle, the
/// storm by sky and ONE WATER are all on in `Settings::default()`, so this is the default realm; a test about an arm (the ground water off, ONE WATER off, the
/// mantle off, no storm by sky) puts that arm off by hand.
fn set_n(n: i32) -> Settings {
    let mut s = Settings { grid_n: n, ..Settings::default() };
    s.ground.on = true;
    s
}

fn played(seed: u32, set: &Settings) -> (Realm, f64) {
    let mut r = Realm::new(world_of(seed), set).expect("the realm");
    let t = Instant::now();
    r.run().expect("the epochs");
    (r, t.elapsed().as_secs_f64())
}

/// A row as text with what the ground water moves set aside: the water row, the air's account in the reservoirs, the caves' and the tubes' rows, and the timings.
fn without_water(row: &EpochRow) -> String {
    let mut r = row.clone();
    r.secs = [0.0; 6];
    r.pan_secs = 0.0;
    r.magma.arc_secs = 0.0;
    r.magma.an_secs = 0.0;
    r.magma.arc_keys_made = 0;
    r.magma.an_keys_made = 0;
    // (11-28: ONE WATER is the default and its row carries the start passes' wall clock, `one_water.secs`; `river.secs` is the rivers'. Both are timings, like the rest above)
    r.one_water.secs = 0.0;
    r.river.secs = 0.0;
    r.water = ground::WaterRow::default();
    r.reservoirs[4] = 0;
    r.karst = KarstRow::default();
    r.tubes = TubeRow::default();
    format!("{r:?}")
}

fn check_water(r: &Realm) {
    assert_eq!(r.water.len(), EPOCHS, "one pass an epoch");
    let mut last_stock = 0i128;
    for (t, row) in r.rows.iter().enumerate() {
        assert!(row.book_ok, "the book broke at epoch {t}");
        let w = &row.water;
        assert!(w.on);
        assert!(w.imbalance.abs() < 1.0e-6, "epoch {t}: the water does not balance ({:e})", w.imbalance);
        assert!(w.converged, "epoch {t}: the solver did not converge ({} Picard)", w.outer);
        last_stock = w.stock_mol;
        // the table is under the ground, over the sea, and a spring is where it is AT the ground
        for (c, cw) in r.water[t].iter().enumerate() {
            if cw.z_m > 0.0 {
                assert!(cw.head_m >= -1.0e-9 && cw.head_m <= cw.z_m + 1.0e-6, "epoch {t} column {c}: head {} under ground {}", cw.head_m, cw.z_m);
                assert!((cw.depth_m - (cw.z_m - cw.head_m)).abs() < 1.0e-6);
                if cw.spring {
                    assert!(cw.depth_m < 1.0e-6);
                }
                // the net water splits whole
                assert!((cw.recharge_m_yr + cw.runoff_m_yr - cw.net_m_yr).abs() < 1.0e-12);
            }
        }
        // the fan bins are the whole land
        assert!((w.fan_bins.iter().sum::<f64>() - 100.0).abs() < 1.0e-6);
    }
    // the pores' water is in the book: the columns hold what the last row says, and the whole book is the first one
    let held: i128 = r.cols.iter().map(|c| c.ground_mol).sum();
    assert_eq!(held, last_stock);
    assert!(r.book().expect("the book").same(&r.book0).is_ok());
}

#[test]
fn n32_the_ground_water_is_exact_and_the_table_is_under_the_ground() {
    let _g = heavy();
    let (r, secs) = played(22, &set_n(32));
    check_water(&r);
    let (stock_mol, mol_per_km3): (i128, f64) = (r.rows.last().unwrap().water.stock_mol, 1.0e9 * 1000.0 * 1000.0 / M_H2O);
    println!("[water] seed 22 N=32: {} columns, {secs:.1} s; the pores hold {:.3e} mol ({:.3e} km3 of water) at the end; passes {:.2} s in all", r.cols.len(), stock_mol as f64, stock_mol as f64 / mol_per_km3, r.water_secs.iter().sum::<f64>());
    for (t, row) in r.rows.iter().enumerate() {
        let w = &row.water;
        println!(
            "[water] t{t:2} {:5} land {:5} springs {:4}: depth mean {:6.1} p10 {:5.1} p50 {:6.1} p90 {:6.1} m | net {:.3} recharge {:.3} runoff {:.3} m/yr | springs {:.2e} shore {:.2e} of {:.2e} m3/yr, BFI {:.2} | WTR>1 {:.0} % (depth p50 {:.1} / {:.1} m) | {} Picard {} CG",
            row.sky, w.land_cells, w.spring_cells, w.depth_mean_m, w.depth_p10_m, w.depth_p50_m, w.depth_p90_m, w.net_mean_m_yr, w.recharge_mean_m_yr, w.runoff_mean_m_yr, w.springs_m3_yr, w.coast_m3_yr, w.recharge_m3_yr, w.bfi,
            100.0 * w.wtr_gt1_share, w.wtr_depth_p50_gt1_m, w.wtr_depth_p50_lt1_m, w.outer, w.cg
        );
    }
}

#[test]
fn n32_with_the_ground_water_off_the_realm_is_the_old_one_and_on_it_changes_only_the_water_the_air_the_caves_and_the_tubes() {
    let _g = heavy();
    let mut off = set_n(32);
    off.ground.on = false;
    // (11-28: ONE WATER is on by default and needs the ground water, so an arm with the ground water off has ONE WATER off by hand. The ground water on is the claim
    // of the water ALONE: ONE WATER is the consumer that moves the erosion, tested by its own tests, so the on arm has it off too: the old arms of this test)
    off.one_water = false;
    // (12-02, lead, on CAVES v4's karst_epoch fix: beds born within an epoch now karstify, and the caves read the ground water's
    // table in one arm and the old offset table in the other; the caves' CO2 draw then moves the air's ppm and temperature by
    // 7e-7 ppm / 4e-11 K at epoch 8. The caves are a consumer of the water, tested by their own tests, so both arms have them
    // off, as ONE WATER above: the claim stays the ground water's alone, to the byte)
    off.karst.on = false;
    let (a, _) = played(22, &off);
    let mut on = set_n(32);
    on.one_water = false;
    on.karst.on = false;
    let (b, _) = played(22, &on);
    assert!(a.water.is_empty() && a.cols.iter().all(|c| c.ground_mol == 0), "off holds no water");
    for t in 0..EPOCHS {
        let (x, y) = (without_water(&a.rows[t]), without_water(&b.rows[t]));
        if x != y {
            let i = x.bytes().zip(y.bytes()).position(|(p, q)| p != q).unwrap_or(0);
            panic!("epoch {t}: the rows differ beyond the water, the air, the caves and the tubes: at {i}: ...{} || {}", &x[i.saturating_sub(80)..(i + 80).min(x.len())], &y[i.saturating_sub(80)..(i + 80).min(y.len())]);
        }
    }
    // and the open ocean's account is the pores' water, to the mole: the open ocean paid it (REALM BOOKS, 12-04: the open ocean has
    // its own account, `Realm::ocean`, apart from the air's; until then both were `air` and this read it there; the air holds none of it)
    let (ah, ao) = (b.ocean[el(El::H)] - a.ocean[el(El::H)], b.ocean[el(El::O)] - a.ocean[el(El::O)]);
    let held: i128 = b.cols.iter().map(|c| c.ground_mol).sum();
    assert_eq!(ah, -2 * held);
    assert_eq!(ao, -held);
    assert_eq!((a.air[el(El::H)], b.air[el(El::H)]), (0, 0));
    assert_eq!(b.air[el(El::O)] - a.air[el(El::O)], 0);
    println!("[water] off against on, seed 22 N=32: 24 epoch rows identical but the water, the air's reservoir, the caves and the tubes; the open ocean paid {held} mol of water");
}

#[test]
fn the_overland_runoff_and_the_recharge_split_the_climates_water_whole() {
    let _g = heavy();
    let (r, _) = played(22, &set_n(32));
    let mut by_top: BTreeMap<&'static str, (u32, f64)> = BTreeMap::new();
    for c in 0..r.cols.len() {
        let t = EPOCHS - 1;
        let s = r.runoff_split(c, t);
        assert!((s.overland_m_yr + s.recharge_m_yr - s.net_m_yr).abs() < 1.0e-12);
        assert!(s.overland_m_yr >= 0.0 && s.recharge_m_yr >= 0.0);
        if r.height[t + 1][r.cols[c].cell] > 0 {
            let name = r.cols[c].beds.last().map_or("none", |b| b.kind.label());
            let e = by_top.entry(name).or_insert((0, 0.0));
            e.0 += 1;
            e.1 += s.overland_m_yr / s.net_m_yr.max(1.0e-300);
        }
    }
    for (k, (n, sum)) in &by_top {
        println!("[water] the last epoch's land columns topped by {k}: {n}, the share of the rain that runs over the ground {:.3}", sum / f64::from(*n));
    }
    // with the ground water off nothing runs over the ground (the old realm's one runoff)
    let mut off = set_n(32);
    off.ground.on = false;
    // (11-28: ONE WATER is on by default and needs the ground water: the arm with the ground water off has ONE WATER off by hand)
    off.one_water = false;
    let (a, _) = played(22, &off);
    let s = a.runoff_split(0, 3);
    assert_eq!((s.overland_m_yr, s.recharge_m_yr), (0.0, s.net_m_yr));
}

#[test]
#[ignore = "N=8 seed 22, ground water off and on (two full plays): writes target/planet-cache/ground-n8.txt"]
fn n8_seed_22_the_ground_water_off_and_on() {
    let _g = heavy();
    // (11-28: ONE WATER is on by default and needs the ground water. This scan is of the ground water alone, so both arms have ONE WATER off by hand, as the test
    // `n32_with_the_ground_water_off_the_realm_is_the_old_one_...` has)
    let mut off = set_n(8);
    off.ground.on = false;
    off.one_water = false;
    let mut on = set_n(8);
    on.one_water = false;
    let (a, sa) = played(22, &off);
    let (b, sb) = played(22, &on);
    let mut s = String::new();
    let mut line = |t: String| {
        s.push_str(&t);
        s.push('\n');
    };
    line(format!("[water:n8] seed 22 N=8: off {sa:.1} s, on {sb:.1} s wall; the passes took {:.1} s in all ({:.1} s the most)", b.water_secs.iter().sum::<f64>(), b.water_secs.iter().cloned().fold(0.0, f64::max)));
    let differ: Vec<usize> = (0..EPOCHS).filter(|&t| without_water(&a.rows[t]) != without_water(&b.rows[t])).collect();
    line(format!("[water:n8] epochs whose rows differ beyond the water, the air, the caves and the tubes: {differ:?}"));
    for (tag, r) in [("off", &a), ("on", &b)] {
        let (k, tb) = (r.karst_report(), r.tube_report());
        line(format!(
            "[water:n8] {tag}: PRESENT tubes {:.4} (dry {:.4}, partly {:.4}, flooded {:.4}), made {:.2}; cave passages {} (dry {}, at the table {}, flooded {})",
            tb.count, tb.dry, tb.partly, tb.flooded, tb.made, k.levels, k.dry, k.water_table, k.flooded
        ));
        let mut tm = 0.0;
        for row in &r.rows {
            tm += row.tubes.made;
        }
        line(format!("[water:n8] {tag}: tubes made over the 24 epochs {tm:.1}"));
        for (t, row) in r.rows.iter().enumerate() {
            if row.tubes.count > 0.0 || row.karst.levels > 0 {
                line(format!(
                    "[water:n8] {tag} t{t:2}: tubes held {:.3} (dry {:.3}, partly {:.3}, flooded {:.3}), {:.2} km; cave levels {} (dry {}, at the table {}, flooded {})",
                    row.tubes.count, row.tubes.dry, row.tubes.partly, row.tubes.flooded, row.tubes.length_km, row.karst.levels, row.karst.dry, row.karst.water_table, row.karst.flooded
                ));
            }
        }
    }
    for (t, row) in b.rows.iter().enumerate() {
        let w = &row.water;
        line(format!(
            "[water:n8] t{t:2} {:5} land {:5} springs {:5}: depth mean {:6.1} p10 {:5.1} p50 {:6.1} p90 {:6.1} m | recharge {:.3} runoff {:.3} m/yr | springs {:.2e} shore {:.2e} of {:.2e} m3/yr (imbalance {:.1e}), BFI {:.2} | WTR>1 {:.0} % (depth p50 {:.1} / {:.1} m) | Fan bins % {:?} | {} Picard {} CG {:.1} s",
            row.sky, w.land_cells, w.spring_cells, w.depth_mean_m, w.depth_p10_m, w.depth_p50_m, w.depth_p90_m, w.recharge_mean_m_yr, w.runoff_mean_m_yr, w.springs_m3_yr, w.coast_m3_yr, w.recharge_m3_yr, w.imbalance, w.bfi,
            100.0 * w.wtr_gt1_share, w.wtr_depth_p50_gt1_m, w.wtr_depth_p50_lt1_m, w.fan_bins.iter().map(|x| (x * 10.0).round() / 10.0).collect::<Vec<_>>(), w.outer, w.cg, b.water_secs[t]
        ));
    }
    line(format!("[water:n8] the pores hold {:.3e} mol at the end; reservoirs[4] (the air's account): off {:.3e}, on {:.3e}", b.rows.last().unwrap().water.stock_mol as f64, a.rows.last().unwrap().reservoirs[4] as f64, b.rows.last().unwrap().reservoirs[4] as f64));
    print!("{s}");
    let _ = std::fs::write("target/planet-cache/ground-n8.txt", &s);
    // (the checks come after the numbers are written: a two-hour play is not lost to an assertion)
    check_water(&b);
}

#[test]
#[ignore = "scan: SEED (default 29), N (default 32): (c) what the infiltration law says about the runoff over young lava, against the measured erosion of it; writes target/planet-cache/ground-c.txt"]
fn ground_scan_c_the_runoff_over_young_lava_against_its_measured_erosion() {
    let _g = heavy();
    let seed: u32 = std::env::var("SEED").ok().and_then(|s| s.parse().ok()).unwrap_or(29);
    let n: i32 = std::env::var("N").ok().and_then(|s| s.parse().ok()).unwrap_or(32);
    let (r, secs) = played(seed, &set_n(n));
    let mut s = String::new();
    let mut line = |t: String| {
        s.push_str(&t);
        s.push('\n');
    };
    line(format!("[water:c] seed {seed} N={n}: {} columns, {secs:.1} s", r.cols.len()));
    // the last epoch: the columns whose top bed is lava, by the age of the lava; the relief law's E (m/Myr) and the overland share
    let t = EPOCHS - 1;
    let (mut n_lava, mut sum_share, mut sum_e, mut sum_e_late, mut n_late) = (0u32, 0.0f64, 0.0f64, 0.0f64, 0u32);
    for c in 0..r.cols.len() {
        if r.height[t + 1][r.cols[c].cell] <= 0 {
            continue;
        }
        let Some(top) = r.cols[c].beds.last() else { continue };
        if top.kind != Kind::Flow {
            continue;
        }
        let sp = r.runoff_split(c, t);
        let age_yr = r.ground_rocks(c, t).first().map_or(f64::NAN, |x| x.age_yr);
        n_lava += 1;
        sum_share += sp.overland_m_yr / sp.net_m_yr.max(1.0e-300);
        sum_e += r.tube_e_m_yr[c] * 1.0e6;
        if r.tube_window_yr[c] > 0.0 {
            n_late += 1;
            sum_e_late += r.tube_e_late_m_yr[c] * 1.0e6;
        }
        line(format!(
            "[water:c] column {c}: top is lava {:.1} Myr old, net water {:.3} m/yr, overland {:.3e} m/yr (share {:.3e}), the relief law's E {:.0} m/Myr (window {:.0}); the table is {:.1} m down",
            age_yr * 1.0e-6, sp.net_m_yr, sp.overland_m_yr, sp.overland_m_yr / sp.net_m_yr.max(1.0e-300), r.tube_e_m_yr[c] * 1.0e6, r.tube_e_late_m_yr[c] * 1.0e6, r.water_of(t, c).map_or(f64::NAN, |w| w.depth_m)
        ));
    }
    line(format!(
        "[water:c] {n_lava} lava-topped land columns in the last epoch: mean overland share {:.3e}; the relief law's E {:.0} m/Myr mean ({n_late} with plume lava in the present window: {:.0} m/Myr); measured: Kauai interfluve 5 (Mackey), 8.5 (Craig & Poreda), channels 20-30, basins 3-130 m/Myr",
        sum_share / f64::from(n_lava.max(1)), sum_e / f64::from(n_lava.max(1)), sum_e_late / f64::from(n_late.max(1))
    ));
    print!("{s}");
    let _ = std::fs::write("target/planet-cache/ground-c.txt", &s);
}

#[test]
#[ignore = "scan: SEEDS (comma list, default 25,29) at N=32: the present's tubes and passages with the ground water off against on, and the table under the shield's lava"]
fn ground_scan_seeds_at_n32() {
    let _g = heavy();
    let seeds: Vec<u32> = std::env::var("SEEDS").unwrap_or_else(|_| "25,29".to_string()).split(',').filter_map(|s| s.trim().parse().ok()).collect();
    let mut s = String::new();
    for seed in seeds {
        // (11-28: the ground water alone, so both arms have ONE WATER off by hand: it is on by default and needs the ground water)
        let mut off = set_n(32);
        off.ground.on = false;
        off.one_water = false;
        let mut on = set_n(32);
        on.one_water = false;
        let (a, sa) = played(seed, &off);
        let (b, sb) = played(seed, &on);
        let (ta, tb, ka, kb) = (a.tube_report(), b.tube_report(), a.karst_report(), b.karst_report());
        let t = format!(
            "[water:n32] seed {seed:2}: PRESENT tubes off {:.4} (dry {:.4}, partly {:.4}, flooded {:.4}) / on {:.4} (dry {:.4}, partly {:.4}, flooded {:.4}, {:.3} km); made {:.2} / {:.2}; passages off {} / on {}; the last epoch's land plume lava columns {} ({:.0} s, {:.0} s)",
            ta.count, ta.dry, ta.partly, ta.flooded, tb.count, tb.dry, tb.partly, tb.flooded, tb.length_km, ta.made, tb.made, ka.levels, kb.levels, b.rows.last().map_or(0, |x| x.tubes.by_setting[0]), sa, sb
        );
        println!("{t}");
        s.push_str(&t);
        s.push('\n');
        // the table under the lava columns of the last epoch
        let tl = EPOCHS - 1;
        for c in 0..b.cols.len() {
            if b.height[tl + 1][b.cols[c].cell] > 0 && b.cols[c].beds.last().map_or(false, |x| x.kind == Kind::Flow) {
                if let Some(w) = b.water_of(tl, c) {
                    let l = format!(
                        "[water:n32] seed {seed} column {c}: ground {:.0} m, the table {:.1} m down (spring {}), recharge {:.3} runoff {:.3} m/yr, surface K {:.2e} m/yr; its tubes {}",
                        w.z_m, w.depth_m, w.spring, w.recharge_m_yr, w.runoff_m_yr, w.k_inf_m_yr, b.cols[c].tubes.iter().map(|t| format!("{:.3} ({:?})", t.count, t.state)).collect::<Vec<_>>().join(", ")
                    );
                    println!("{l}");
                    s.push_str(&l);
                    s.push('\n');
                }
            }
        }
        let _ = std::fs::write("target/planet-cache/ground-n32-seeds.txt", &s);
        // (the checks come after the numbers are written)
        check_water(&b);
    }
    let _ = std::fs::write("target/planet-cache/ground-n32-seeds.txt", &s);
}

#[test]
fn a_cell_belongs_to_the_column_of_its_block_and_every_column_owns_its_own_cell() {
    let _g = heavy();
    for n in [32, 16, 8] {
        let r = Realm::new(world_of(22), &set_n(n)).expect("the realm");
        for (c, col) in r.cols.iter().enumerate() {
            assert_eq!(r.col_of_cell(col.cell), c, "N={n}: column {c} at {:?} does not own its own cell", col.at);
        }
        // every map cell has a column, and it is the one whose block holds it (the last block takes the map's remainder)
        let mut counts = vec![0u32; r.cols.len()];
        for cell in 0..N {
            let c = r.col_of_cell(cell);
            assert!(c < r.cols.len());
            counts[c] += 1;
            let ((x, y), (cx, cy)) = (((cell as i32) % W, (cell as i32) / W), r.cols[c].at);
            assert!((x - cx).abs() <= n + (W % n) && (y - cy).abs() <= n + (H % n), "N={n}: cell ({x},{y}) is far from its column {:?}", r.cols[c].at);
        }
        assert_eq!(counts.iter().sum::<u32>() as usize, N);
    }
}

#[test]
#[ignore = "N (default 8), UPTO (default 8) epochs of seed 22, with GW_DUMP_EPOCH set: the record of a pass for the solver's own tests (target/planet-cache/gw-dump-<t>.txt)"]
fn ground_dump_a_pass_of_seed_22() {
    let _g = heavy();
    let n: i32 = std::env::var("N").ok().and_then(|s| s.parse().ok()).unwrap_or(8);
    let upto: usize = std::env::var("UPTO").ok().and_then(|s| s.parse().ok()).unwrap_or(8);
    let mut r = Realm::new(world_of(22), &set_n(n)).expect("the realm");
    for _ in 0..upto {
        r.step().expect("an epoch");
    }
}

fn reground_all(r: &mut Realm, t_done: usize) {
    r.height.pop();
    r.elev.pop();
    r.sea_level_m.pop();
    r.grounds.pop();
    r.crust_hist.pop();
    r.relief.pop();
    r.base_frac.pop();
    r.self_w.pop();
    r.loads.pop();
    r.ground_next(t_done).expect("the ground");
}

#[test]
#[ignore = "diagnosis (the lead's order of 11-27): why every stand fails in the thick-limestone realm with the ground water on; FIX=1 makes the start table again after the limestone is laid; writes target/planet-cache/ground-limestone-diag.txt"]
fn ground_diagnose_the_thick_limestone_stands() {
    let _g = heavy();
    let fix = std::env::var("FIX").map_or(false, |v| v == "1");
    let mut set = set_n(32);
    set.karst.drip_p_soil_atm = Some(1.0e-2);
    let mut r = Realm::new(world_of(22), &set).expect("the realm");
    while r.t_next < EPOCHS - 4 {
        let row = r.step().expect("the epoch");
        r.rows.push(row);
    }
    let t0 = r.t_next;
    let area = r.area_m2();
    let n_mol = (3000.0 * area * 0.6 / (molar_volume(Phase::Calcite).expect("calcite") * 1.0e-6)).floor() as i64;
    for c in 0..r.cols.len() {
        if r.height[t0][r.cols[c].cell] <= 0 {
            continue;
        }
        let mut layer = Layer::new(Origin::Precipitated, r.age_ka(t0 - 1)).with_texture(400, 8);
        layer.add(Phase::Calcite, n_mol).expect("calcite");
        r.cols[c].beds.push(Bed { layer, kind: Kind::Carbonate, born: t0 - 1, meta: None, no_assemblage: None });
        for (e, per) in [(El::Ca, 1i128), (El::C, 1), (El::O, 3)] {
            r.brought[e as usize] -= per * i128::from(n_mol);
        }
    }
    reground_all(&mut r, t0 - 1);
    if fix {
        // the start table of the first epoch played, made again on the stack that now holds the limestone
        let mut scratch = EpochRow::default();
        r.ground_epoch(t0 - 1, &mut scratch).expect("the start table again");
    }
    r.book0 = r.book().expect("the book");
    let mut s = String::new();
    let mut line = |t: String| {
        s.push_str(&t);
        s.push('\n');
    };
    line(format!("[diag] ground water on, start table {}", if fix { "made again on the limestone's stack" } else { "the epoch before's (made before the limestone was laid)" }));
    let mut cache = caves::Cache::new();
    while r.t_next < EPOCHS {
        let t = r.t_next;
        let row = r.step().expect("the epoch");
        let k = &row.karst;
        line(format!("[diag] e{t}: limestone cols {} passages {} new {} failed stands {} (templates {})", k.limestone_cols, k.levels, k.new_levels, k.failed_stands, k.templates));
        // the numbers of the limestone columns this epoch: both tables, the base levels, the head the conduit was driven by, the recharge, the capture time
        let (mut n, mut heads_old, mut heads_new, mut falls_old, mut falls_new, mut tcap_old, mut tcap_new, mut stale) = (0u32, vec![], vec![], vec![], vec![], vec![], vec![], 0u32);
        let te = r.set.epoch_years;
        for c in 0..r.cols.len() {
            let (s0, s1) = (r.elev[t][c], r.elev[t + 1][c]);
            if r.karst_beds(c, s1).is_empty() || s1 <= 0.0 {
                continue;
            }
            let cell = r.cols[c].cell;
            let (b0, b1) = (r.karst_base_m(&r.height[t], cell), r.karst_base_m(&r.height[t + 1], cell));
            let (r0, r1) = ((s0 - b0).max(0.0), (s1 - b1).max(0.0));
            let (o0, o1) = (b0 + 5.0f64.min(0.5 * r0), b1 + 5.0f64.min(0.5 * r1));
            let (n0, n1) = (if t > 0 { r.table_m(t - 1, c) } else { None }, r.table_m(t, c));
            let (Some(n0), Some(n1)) = (n0, n1) else { continue };
            n += 1;
            stale += u32::from(t == t0 && !fix);
            let (h_old, h_new) = (0.5 * (r0 + r1), 0.5 * ((n0 - b0).max(0.0) + (n1 - b1).max(0.0)));
            heads_old.push(h_old);
            heads_new.push(h_new);
            falls_old.push((o0 - o1) / te * 1.0e6);
            falls_new.push((n0 - n1) / te * 1.0e6);
            // the capture time of a 1 km fracture at those heads and the recharge of each
            let w = r.water_of(t, c).copied().unwrap_or_default();
            let (tk, p) = (row.t_k, row.p_co2_ppm * 1.0e-6);
            let runoff = r.runoff_of(c, t);
            for (h, rech, out) in [(h_old, runoff, &mut tcap_old), (h_new, w.recharge_m_yr, &mut tcap_new)] {
                let key = caves::key_of(tk, p, rech.max(1.0e-3), h, 1000.0, area, 0.0);
                out.push(cache.get(&r.set.karst, &key).map_or(f64::INFINITY, |t| t.t_cap_yr));
            }
        }
        let med = |v: &mut Vec<f64>| -> f64 {
            v.sort_by(|a, b| a.partial_cmp(b).unwrap());
            if v.is_empty() { f64::NAN } else { v[v.len() / 2] }
        };
        line(format!(
            "[diag] e{t}: {n} limestone columns ({stale} on the stale start table): head the conduit saw, median {:.1} m old rule / {:.1} m ground water; the table's fall {:.1} / {:.1} m per Myr (median; stand 10 m, so a stand lasts {:.2} / {:.2} Myr); capture time of a 1 km fracture {:.2e} / {:.2e} yr (a stand's years: {:.2e} / {:.2e})",
            med(&mut heads_old.clone()), med(&mut heads_new.clone()), med(&mut falls_old.clone()), med(&mut falls_new.clone()),
            10.0 / med(&mut falls_old.clone()).abs().max(1.0e-9), 10.0 / med(&mut falls_new.clone()).abs().max(1.0e-9),
            med(&mut tcap_old), med(&mut tcap_new),
            1.0e6 * 10.0 / med(&mut falls_old.clone()).abs().max(1.0e-9), 1.0e6 * 10.0 / med(&mut falls_new.clone()).abs().max(1.0e-9)
        ));
        r.rows.push(row);
    }
    print!("{s}");
    let _ = std::fs::write(format!("target/planet-cache/ground-limestone-diag{}.txt", if fix { "-fixed" } else { "" }), &s);
}

// ---------------------------------------------------------------------------
// ONE WATER (`Settings::one_water`, HANDOFF-FIRST-PRINCIPLES.md "ONE WATER DESIGN"): the erosion from the water that is really in the streams
// ---------------------------------------------------------------------------

/// A row as text with its timings zeroed (two plays of one realm give the same text).
fn untimed_row(row: &EpochRow) -> String {
    let mut r = row.clone();
    r.secs = [0.0; 6];
    r.pan_secs = 0.0;
    r.karst.secs = 0.0;
    r.tubes.secs = 0.0;
    r.river.secs = 0.0;
    // (11-28: ONE WATER is the default and its row carries the start passes' wall clock; two plays of one realm differ in it and in nothing else)
    r.one_water.secs = 0.0;
    r.magma.arc_secs = 0.0;
    r.magma.an_secs = 0.0;
    r.magma.arc_keys_made = 0;
    r.magma.an_keys_made = 0;
    // (11-29: the implicit coupling's own count of its solves, `river::Row::relief_*`: the rows the golden digests were pinned on have no such fields, so they are
    // set to the default and their text is taken out, and the digest reads the play's physics alone, as before them)
    r.river.relief_solves = 0;
    r.river.relief_water_passes = 0;
    r.river.relief_residual_m = 0.0;
    r.river.relief_residuals_m = Vec::new();
    r.river.relief_moving_cells = Vec::new();
    format!("{r:?}").replace("relief_solves: 0, relief_residual_m: 0.0, relief_water_passes: 0, relief_residuals_m: [], relief_moving_cells: [], ", "")
}

fn fnv(s: &str) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for b in s.bytes() {
        h = (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3);
    }
    h
}

#[test]
#[ignore = "the digest of four N=32 plays (rows, water, beds, book), for the comparison of this tree against the tree before ONE WATER: TAG names target/planet-cache/onewater-golden-<TAG>.txt"]
fn onewater_golden_digest() {
    let _g = heavy();
    let tag = std::env::var("TAG").unwrap_or_else(|_| "new".to_string());
    let mut out = String::new();
    let mut arms: Vec<(&str, u32, Settings)> = Vec::new();
    arms.push(("default", 22, Settings { grid_n: 32, ..Settings::default() }));
    arms.push(("ground", 22, set_n(32)));
    let mut with_rivers = set_n(32);
    with_rivers.river.on = true;
    arms.push(("ground+rivers", 22, with_rivers));
    arms.push(("ground-seed29", 29, set_n(32)));
    for (name, seed, set) in arms {
        let (r, _) = played(seed, &set);
        for (t, row) in r.rows.iter().enumerate() {
            out.push_str(&format!("[{name}] e{t} row {:016x} {}\n", fnv(&untimed_row(row)), untimed_row(row)));
        }
        let beds: String = r.cols.iter().map(|c| format!("{}:{}:{:?};", c.beds.len(), c.ground_mol, c.beds.last().map(|b| (b.kind.label(), b.born)))).collect();
        out.push_str(&format!("[{name}] beds {:016x}\n[{name}] water {:016x}\n[{name}] book {:?}\n", fnv(&beds), fnv(&format!("{:?}", r.water)), r.book().expect("the book").el.iter().map(|x| *x as i64).collect::<Vec<_>>()));
        println!("[golden] {name} seed {seed}: {} rows, beds {:016x}", r.rows.len(), fnv(&beds));
    }
    let _ = std::fs::write(format!("target/planet-cache/onewater-golden-{tag}.txt"), &out);
}

/// The realm at N with the ground water and ONE WATER on.
fn one_water_n(n: i32) -> Settings {
    let mut s = set_n(n);
    s.one_water = true;
    s
}

/// (11-28) The water as it was first built, for the old arms of the scans: the ground water on, the mantle off, the one storm, ONE WATER off. It is what `set_n` gave
/// before the water became the default.
fn first_water_n(n: i32) -> Settings {
    let mut s = set_n(n);
    s.one_water = false;
    s.ground.mantle = false;
    s.ground.storm_by_sky = None;
    s
}

/// The process's CPU seconds so far (user + system, all threads; Linux).
fn cpu_secs() -> f64 {
    std::fs::read_to_string("/proc/self/stat")
        .ok()
        .and_then(|s| {
            let rest = s.rsplit_once(')')?.1.to_string();
            let f: Vec<&str> = rest.split_whitespace().collect();
            Some((f.get(11)?.parse::<f64>().ok()? + f.get(12)?.parse::<f64>().ok()?) / 100.0)
        })
        .unwrap_or(f64::NAN)
}

const CLASS_NAMES: [&str; 5] = ["crystalline", "lava", "carbonate", "debris", "evaporite"];

/// The caves' inflow saturation of the epoch just stepped (`Realm::karst_cin`: the Ca the soil box handed the rain over the caves' own ceq, before the 0.95 clamp
/// `c_in_frac` is given), over the columns that stood on land at the epoch's start, carry a limestone bed (not marble) and ran the caves: how many, the mean raw ratio, the mean
/// as the caves take it (clamped to 0.95), and the mean of those whose TOP bed is that limestone.
fn cin_line(r: &Realm, t: usize, row: &EpochRow) -> String {
    let (mut n, mut raw, mut clamped, mut nt, mut raw_top) = (0u32, 0.0f64, 0.0f64, 0u32, 0.0f64);
    for c in 0..r.cols.len() {
        let x = r.karst_cin[c];
        if !x.is_finite() || r.height[t][r.cols[c].cell] <= 0 || !r.cols[c].beds.iter().any(|b| b.kind == Kind::Carbonate && b.meta.is_none()) {
            continue;
        }
        n += 1;
        raw += x;
        clamped += x.clamp(0.0, 0.95);
        if r.cols[c].beds.last().map_or(false, |b| b.kind == Kind::Carbonate && b.meta.is_none()) {
            nt += 1;
            raw_top += x;
        }
    }
    let m = |a: f64, k: u32| if k > 0 { a / f64::from(k) } else { f64::NAN };
    // the soil box dissolves to the open-system value, the caves' ratio is to the closed one: the raw ratio over ceq_open / ceq_closed is the soil box's saturation of the open ceq
    let (tk, p_atm) = (row.zone_land_annual_k, row.p_co2_ppm * 1.0e-6 / 1.01325);
    let k_oc = karst::ceq_open(tk, p_atm) / karst::ceq_closed(tk, p_atm).ceq;
    format!("caves' inflow saturation c_in/ceq_closed on {n} limestone-bearing land columns: raw mean {:.3} (= {:.3} of the open ceq, ceq_open/ceq_closed {k_oc:.2}), as the caves take it (clamped to 0.95) {:.3}; limestone-TOPPED at the end {nt}: raw mean {:.3} ({:.3} of the open ceq; s = {})", m(raw, n), m(raw, n) / k_oc, m(clamped, n), m(raw_top, nt), m(raw_top, nt) / k_oc, r.set.one_water_saturation)
}

/// `played` that also records `cin_line` after every epoch.
fn played_cin(seed: u32, set: &Settings) -> (Realm, f64, Vec<String>) {
    let mut r = Realm::new(world_of(seed), set).expect("the realm");
    let t0 = Instant::now();
    let mut lines = Vec::new();
    while r.t_next < EPOCHS {
        let t = r.t_next;
        let row = r.step().expect("the epochs");
        lines.push(cin_line(&r, t, &row));
        r.rows.push(row);
    }
    (r, t0.elapsed().as_secs_f64(), lines)
}

#[test]
fn one_water_needs_the_ground_water_and_says_so() {
    // (11-28: the ground water is on by default, so the case "ONE WATER without the ground water" is built by hand: the ground water is put off)
    let mut s = Settings { grid_n: 32, one_water: true, ..Settings::default() };
    s.ground.on = false;
    let e = Realm::new(world_of(22), &s).err().expect("one_water without the ground water is refused");
    assert!(e.contains("ground.on"), "the error says what is missing: {e}");
    s.ground.on = true;
    assert!(Realm::new(world_of(22), &s).is_ok(), "with the ground water on it is accepted");
    // (11-28: the default is the water: ground water, ONE WATER; it was `!one_water`, "the default is off")
    assert!(Settings::default().one_water && Settings::default().ground.on, "the default is on");
}

#[test]
fn one_water_the_step_law_is_the_old_one_when_it_ignores_the_step() {
    // `relief_path_steps` with a law that does not read the step is `relief_path_with_cut`, number for number; a law that changes at step k0 changes the path from k0 on only
    let set = Settings::default();
    let (years, f) = (set.epoch_years, set.rho_continent / set.rho_mantle);
    let d = &set.denude;
    for (r0, q) in [(350.0, 1.612), (700.0, 0.3), (1200.0, 0.05), (0.0, 0.3)] {
        let e = |r: f64| denude::denudation_in_climate_m_yr(d, r, q);
        for cut in [None, Some(300)] {
            let a = relief_path_with_cut(r0, years, f, set.iso_steps, set.iso_max_windows, set.iso_window_ratio, cut, &e);
            let b = relief_path_steps(r0, years, f, set.iso_steps, set.iso_max_windows, set.iso_window_ratio, cut, &|_, r| e(r));
            assert_eq!((a.relief_m, a.e_m_yr, a.strip_m, a.years, a.ends, a.total_m, a.late_from), (b.relief_m, b.e_m_yr, b.strip_m, b.years, b.ends, b.total_m, b.late_from));
        }
        let k0 = 300;
        let late = |r: f64| denude::denudation_in_climate_m_yr(d, r, 1.0e-4);
        let a = relief_path_with_cut(r0, years, f, set.iso_steps, set.iso_max_windows, set.iso_window_ratio, Some(k0), &e);
        let b = relief_path_steps(r0, years, f, set.iso_steps, set.iso_max_windows, set.iso_window_ratio, Some(k0), &|k, r| if k >= k0 { late(r) } else { e(r) });
        assert_eq!(a.relief_m[..=k0], b.relief_m[..=k0], "the path before the step is the same");
        assert_eq!(a.e_m_yr[..k0], b.e_m_yr[..k0]);
        if r0 > 0.0 {
            assert!(b.e_m_yr[k0] < a.e_m_yr[k0] && b.total_m < a.total_m, "the dry window strips less: {} {}", b.total_m, a.total_m);
        }
    }
}

#[test]
fn one_water_the_relief_law_reads_the_streams_water_and_a_carbonate_top_its_own_dissolution() {
    // epoch 0 of the realm at N = 32, ONE WATER on: the column's path is the old law on its block's stream runoff, with E_sol under it on a carbonate top and the
    // young lava's own water in the present's window (the start data is set by hand: the arithmetic is what is under test)
    let _g = heavy();
    let mut r = Realm::new(world_of(22), &one_water_n(32)).expect("the realm");
    let row = r.step().expect("epoch 0");
    assert!(row.one_water.on && r.start_water.len() == 1 && row.book_ok);
    let set = r.set.clone();
    let d = &set.denude;
    let t = 0;
    let c = (0..r.cols.len()).filter(|&c| r.height[t][r.cols[c].cell] > 0).max_by(|&a, &b| r.relief[t][a].partial_cmp(&r.relief[t][b]).unwrap()).expect("a land column");
    let sw = r.start_water[t].clone();
    let q = sw.q_col[c];
    assert!(q > 0.0 && q.is_finite());
    r.base_frac[t][c] = 1.0f32;
    // (a) q_s in place of the sky's number: the relief term on q, E0 as it was
    r.start_water[t].late[c] = None;
    r.start_water[t].e_sol[c] = None;
    let p = r.iso_path(c, t);
    let want = relief_path_cut(f64::from(r.relief[t][c]), set.epoch_years, q, &set, None);
    // RESTATED 11-29 (the lead): the rivers are a default now, and a column's path also carries the rock its river slots take that epoch, a constant rate `x`
    // over the epoch (`Realm::river_extra_at`; `iso_path_cut` adds it after the law). This test's own arithmetic is the law's, so the rivers' term is added to
    // it where the path is compared with it. With the rivers off x is 0.0 and every line is the old one to the bit.
    let x = r.river_extra_at(c, t);
    assert_eq!(p.relief_m, want.relief_m, "the relief decays on the stream runoff");
    assert!((p.total_m - (want.total_m + x * set.epoch_years)).abs() <= 1e-9 * want.total_m.max(1.0), "{} {}", p.total_m, want.total_m + x * set.epoch_years);
    // (b) a carbonate top: E_sol is the background under the relief term, which stays on top with its factor
    let es = 3.0e-6;
    r.start_water[t].e_sol[c] = Some(es);
    let bg0 = denude::denudation_in_climate_m_yr(d, 0.0, r.runoff_of(c, t));
    let p2 = r.iso_path(c, t);
    for k in 0..p2.e_m_yr.len() {
        let want_e = es + (want.e_m_yr[k] - bg0).max(0.0) + x;
        assert!((p2.e_m_yr[k] - want_e).abs() <= 1e-12, "edge {k}: {} {}", p2.e_m_yr[k], want_e);
    }
    assert!((p2.total_m - (p.total_m + (es - bg0) * set.epoch_years)).abs() <= 1e-6 * p.total_m.max(1.0), "{} {}", p2.total_m, p.total_m + (es - bg0) * set.epoch_years);
    // (c) the present's window: from the step it starts at the lava's own overland water and E0 (the carbonate is covered)
    let (k0, ql) = (300usize, 1.0e-4);
    r.start_water[t].late[c] = Some((k0, ql));
    let cut = Some(k0);
    let p3 = r.iso_path_cut(c, t, cut);
    assert_eq!(p3.relief_m[..=k0], p2.relief_m[..=k0]);
    let late_law = |rr: f64| denude::denudation_in_climate_m_yr(d, rr, ql);
    assert!((p3.e_m_yr[k0] - (late_law(p3.relief_m[k0]) + x)).abs() <= 1e-12, "the window's first edge is the lava's law: {} {}", p3.e_m_yr[k0], late_law(p3.relief_m[k0]) + x);
    assert!(p3.e_m_yr[k0 - 1] > 0.0 && (p3.e_m_yr[k0 - 1] - p2.e_m_yr[k0 - 1]).abs() <= 1e-12, "before it the carbonate's");
    assert!(p3.late_from.is_some());
    // the cut only splits a window: with and without it the total is the same
    let p3b = r.iso_path_cut(c, t, None);
    assert!((p3.total_m - p3b.total_m).abs() <= 1e-9 * p3b.total_m.max(1.0), "{} {}", p3.total_m, p3b.total_m);
    println!("[one water] column {c}: relief {:.0} m, block q_s {q:.4} m/yr (net {:.3}); E at the start {:.1} m/Myr on q_s, {:.1} with E_sol {:.1}, {:.1} in the lava's window (q {ql:.0e})", r.relief[t][c], r.runoff_of(c, t), want.e_m_yr[0] * 1e6, p2.e_m_yr[0] * 1e6, es * 1e6, p3.e_m_yr[k0] * 1e6);
}

#[test]
fn n32_one_water_keeps_the_book_exact_and_the_streams_water_inside_the_net() {
    let _g = heavy();
    let (r, secs) = played(22, &one_water_n(32));
    check_water(&r);
    assert_eq!(r.start_water.len(), EPOCHS);
    let mut end_stock = 0i128;
    for (t, row) in r.rows.iter().enumerate() {
        assert!(row.book_ok, "the book broke at epoch {t}");
        let w = &row.one_water;
        assert!(w.on && w.land_cols > 0 || row.land_cols == 0);
        let net = r.runoff_of(0, t);
        let sw = &r.start_water[t];
        // what the streams carry is what fell on the land less what goes under the shore: never more than the net water over all the land, and every cell's is >= its overland share
        let cells: Vec<usize> = (0..N).filter(|&i| r.height[t][i] > 0).collect();
        let total: f64 = cells.iter().map(|&i| sw.q_cell[i]).sum();
        assert!(total <= net * cells.len() as f64 * (1.0 + 1.0e-6), "epoch {t}: streams carry {total} of {}", net * cells.len() as f64);
        assert!(cells.iter().all(|&i| sw.q_cell[i] >= 0.0 && sw.q_cell[i].is_finite()));
        assert!((0..N).filter(|&i| r.height[t][i] <= 0).all(|i| sw.q_cell[i] == 0.0), "no stream on the sea");
        assert!(w.cell_q_net_mean <= 1.0 + 1.0e-6 || w.land_cols == 0);
        end_stock = row.water.stock_mol;
    }
    let held: i128 = r.cols.iter().map(|c| c.ground_mol).sum();
    assert_eq!(held, end_stock, "the start passes put nothing in the pores");
    assert!(r.book().expect("the book").same(&r.book0).is_ok());
    // the JSON carries the row
    let json = to_json(&r);
    assert_eq!(json.matches("\"one_water\":{\"land_cols\"").count(), EPOCHS);
    println!("[one water] seed 22 N=32 on: {secs:.1} s, the start passes {:.1} s in all", r.rows.iter().map(|x| x.one_water.secs).sum::<f64>());
}

#[test]
fn n32_one_water_on_is_the_default_realm_and_off_keeps_no_start_data_and_both_keep_the_book() {
    // (renamed from `n32_one_water_off_is_the_realm_and_on_keeps_the_book`, which named the old default)
    // the default realm and the flag named give equal rows and books; the flag off keeps no start data and no row; both keep `Book::same` every epoch.
    // (11-28: ONE WATER is the default, so the pair "the default and the flag named" is now the default and the flag named ON; the flag off, which was the default's
    // run, is a play of its own with the flag put off by hand, and it keeps the claims the off run had: no start data, no ONE WATER row)
    let _g = heavy();
    let plain = Settings { grid_n: 32, ..Settings::default() };
    let named = Settings { grid_n: 32, one_water: true, ..Settings::default() };
    let off = Settings { grid_n: 32, one_water: false, ..Settings::default() };
    let (a, _) = played(22, &plain);
    let (b, _) = played(22, &named);
    for t in 0..EPOCHS {
        assert_eq!(untimed_row(&a.rows[t]), untimed_row(&b.rows[t]), "epoch {t}: the rows differ");
    }
    assert_eq!(a.book().expect("the book"), b.book().expect("the book"));
    assert!(a.start_water.len() == EPOCHS && a.rows.iter().all(|r| r.one_water.on), "the default plays ONE WATER");
    // ground on, flag off against on: the book is exact in both, and only the land's rows move
    let (c, _) = played(22, &off);
    for (t, row) in a.rows.iter().enumerate() {
        assert!(row.book_ok && c.rows[t].book_ok, "epoch {t}");
    }
    assert!(c.book().expect("the book").same(&c.book0).is_ok() && a.book().expect("the book").same(&a.book0).is_ok());
    assert!(c.start_water.is_empty() && c.rows.iter().all(|r| !r.one_water.on), "off keeps no start data and no row");
    println!("[one water] N=32: on = the default, 24 rows and the book equal; off keeps no start data; both keep the book every epoch");
}

#[test]
fn one_water_b1_the_erosion_of_a_lava_top_against_its_age_printed() {
    // THE PRINTED BENCHMARK (never asserted as a miss): E = E0 + the relief term on the water the lava top sheds over the ground (the infiltration law of L3 / L7: young
    // lava takes the rain in), at relief 350 and 700 m (a shield flank of 2 and 4 degrees over the realm's 10 km window: young-lava-erosion.md, `denude__tests`), under the humid
    // sky (1.612 m/yr) and the mild one (0.3), beside the same column under the old law (q = the sky's number) and the measurements (young-lava-erosion.md).
    let g = RealmPlanet::of_seed(22).gravity;
    let gset = ground::Set::default();
    let dset = Settings::default().denude;
    let runoff = Settings::default().runoff_m_per_yr;
    let e = |relief: f64, q: f64| denude::denudation_in_climate_m_yr(&dset, relief, q) * 1.0e6;
    println!("[B1] E of a lava top against its age: E0 {:.1} m/Myr; gravity {g:.2} m/s2; the overland share alone (springs not counted: the pass's springs are printed by the seeds' scan)", e(0.0, 0.0));
    println!("[B1] {:>9} | {:>10} {:>9} | {:>34} | {:>34}", "age (yr)", "K_inf m/yr", "share", "humid 1.612: E at 350 / 700 (old law)", "mild 0.3: E at 350 / 700 (old law)");
    let mut prev = 0.0;
    for age in [1.0e3, 1.0e4, 1.0e5, 5.0e5, 1.0e6, 2.0e6, 5.0e6, 1.0e7] {
        let rock = Rock { lith: Lith::Basalt, age_yr: age, th_m: 100.0, porosity: 0.1 };
        let k = gset.surface_k_m_yr(&rock, g);
        let share = gset.runoff_share(k);
        let (qh, qm) = (runoff[0] * share, runoff[2] * share);
        println!(
            "[B1] {age:9.0e} | {k:10.3e} {share:9.2e} | {:7.1} / {:7.1}   ({:6.1} / {:6.1})   | {:7.1} / {:7.1}   ({:6.1} / {:6.1})",
            e(350.0, qh),
            e(700.0, qh),
            e(350.0, runoff[0]),
            e(700.0, runoff[0]),
            e(350.0, qm),
            e(700.0, qm),
            e(350.0, runoff[2]),
            e(700.0, runoff[2])
        );
        assert!(share >= prev - 1.0e-12 || prev == 0.0, "an older lava sheds no less of the rain (L3: its permeability only falls)");
        prev = share;
    }
    println!("[B1] measured (young-lava-erosion.md, section numbers): Holocene flow tops preserved (Kurz 1990 (6), Jefferson 2010 (1): no incision in 10-20 ka); Haleakala summit flow tops 8.5 m/Myr at 0.5 Myr (Craig & Poreda 1986 (5));");
    println!("[B1]   Kauai interfluves 5 m/Myr (Mackey 2014 (4), inferred, 4.4 Myr, 0.6-1.4 m/yr); Cascades chemical lowering 11-18 m/Myr (Jefferson 2010 (1), estimated); Kauai channels 20-30 (Mackey (4)); Kauai basins 3-129 (Ferrier 2013 (11), 4-5 Myr, 0.5-9.5 m/yr)");
}

#[test]
fn one_water_the_limestone_s_is_the_switch_of_the_law_the_caves_run() {
    // s is a setting and its default is the kinetic switch of the rate law `caves::build` runs (`Kinetics::dreybrodt()`): not a second copy of the number
    let s = Settings::default().one_water_saturation;
    let kin = karst::Kinetics::dreybrodt();
    assert!((s - (1.0 - kin.u_switch)).abs() < 1.0e-12, "{s} against the caves' switch {}", 1.0 - kin.u_switch);
    assert_eq!(s, karst::SWITCH_C);
}

/// One measured site of `karst-denudation.md` ("WHAT THE MODEL CAN USE"): label, rain (mm/yr), T (C, None where the source prints none), measured rate (mm/ka) low-high,
/// how it was measured, the row.
type Site = (&'static str, f64, Option<f64>, (f64, f64), &'static str, &'static str);

#[test]
fn one_water_b2_the_dissolution_of_bare_limestone_printed() {
    // THE PRINTED BENCHMARK (never asserted as a hit): E_sol = net x s x ceq(T, air) x V_calcite (W4, amended: s the switch of the caves' law, `Settings::one_water_saturation`),
    // at each site's own printed rainfall and temperature and Earth's air CO2 (400 ppm: judgment, the present's air), beside the measured rate (karst-denudation.md, "WHAT THE
    // MODEL CAN USE"). THE SITES GIVE RAIN, NOT P - E (their evapotranspiration is not printed), so the model's column is an UPPER reading. Where a site prints no T the
    // column uses 15 C (judgment: ceq_open changes by 0.67 to 0.52 mol/m3 over 10 to 25 C). Cucchi's 0.5 and Gabrovsek's 0.3 are what a micrometer on the bare surface reads in years:
    // printed as their own columns, the micrometer sites' (and only those sites') comparison.
    let s = Settings::default().one_water_saturation;
    let v = karst::V_CALCITE * 1.0e-6;
    let e = |rain_mm: f64, t_c: f64, share: f64| rain_mm * 1.0e-3 * share * karst::ceq_open(273.15 + t_c, 4.0e-4) * 1.0e6 * v * 1.0e6;
    let sites: [Site; 17] = [
        ("Kananaskis, Alberta (catchment chemistry; row 2)", 470.0, None, (8.0, 20.0), "hardness x runoff", "Shopov: 14, variation 8-20"),
        ("Judea Range, Israel (36Cl, Avni 2019 via row 4)", 550.0, None, (12.0, 26.0), "36Cl", "19 +/- 7 at 500-600 mm (ABSTRACT-ONLY)"),
        ("Mount Hermon, 900-1200 mm hilltops (row 4)", 1050.0, Some(7.0), (34.0, 50.0), "36Cl", "42 +/- 8 (ABSTRACT-ONLY; soil enhances)"),
        ("Mount Hermon, 1300-1500 mm hilltops (row 4)", 1400.0, Some(7.0), (14.0, 24.0), "36Cl", "19 +/- 5 (ABSTRACT-ONLY)"),
        ("Guizhou, Pingba (row 6)", 1150.0, Some(15.0), (44.0, 44.0), "36Cl, bare pinnacle top", "44"),
        ("Guizhou, Longli, dolomite (row 6)", 1050.0, Some(14.0), (40.0, 40.0), "36Cl, bare pinnacle top", "40 (dolomite)"),
        ("Guizhou, Hezhang (row 6)", 900.0, Some(12.0), (41.0, 41.0), "36Cl, bare pinnacle top", "41"),
        ("Guizhou, Liupanshui (row 6)", 1250.0, Some(11.0), (47.0, 47.0), "36Cl, bare pinnacle top", "47"),
        ("Guizhou, Sinan (row 6)", 1150.0, Some(17.0), (17.0, 17.0), "36Cl, bare pinnacle top", "17"),
        ("Guizhou, Dejiang (row 6)", 1180.0, Some(15.0), (19.0, 19.0), "36Cl, bare pinnacle top", "19"),
        ("SE Alaska, Chichagof (row 11, bare rock 31-38)", 1752.0, None, (31.0, 38.0), "micrometer, 7-9 yr", "31 (windthrow) - 38 (alpine)"),
        ("SE Alaska, Prince of Wales (row 11, over 2540 mm)", 2540.0, None, (31.0, 38.0), "micrometer, 7-9 yr", "31 - 38"),
        ("SE Australia, Cooleman Plain / Yarrangobilly (row 13; rain 950 SECONDARY via Allred)", 950.0, None, (13.0, 13.0), "micrometer, 13 yr", "13"),
        ("SE Australia, Ginninderra (row 13; rain 950 SECONDARY)", 950.0, None, (6.0, 6.0), "micrometer, 13 yr", "6"),
        ("Trieste, Classical Karst (Cucchi 1996, row 14: 0.015 +/- 0.01 mm/yr)", 1350.0, None, (5.0, 25.0), "micrometer, 8 yr", "15 +/- 10 (Dreybrodt & Kaufmann p. 366)"),
        ("Croatia, N. Dalmatia plain, surface tablets (row 7)", 1222.0, Some(14.97), (6.2, 6.6), "tablet weight loss, 1 yr", "6.45 limestone, 6.16 conglomerate, 6.63 Lipica"),
        ("Croatia, Vis Island, tablets on the ground (row 9)", 1288.9, Some(16.5), (1.54, 3.83), "tablet weight loss, 364 d", "mean 2.88"),
    ];
    println!("[B2] E_sol (m/Myr = mm/ka) at each site's own rain and T, air CO2 400 ppm; s = {s} (the caves' switch) | micrometer s: 0.5 (Cucchi) / 0.3 (Gabrovsek) | the rain is not P - E: the model column is an upper reading");
    for (label, rain, t_c, (lo, hi), how, printed) in sites {
        let tc = t_c.unwrap_or(15.0);
        let micrometer = how.starts_with("micrometer") || how.starts_with("tablet");
        let (m_s, m_05, m_03) = (e(rain, tc, s), e(rain, tc, 0.5), e(rain, tc, 0.3));
        let inside = |x: f64| if x >= lo * 0.5 && x <= hi * 2.0 { "within a factor 2 of the range" } else if x > hi { "ABOVE the range by more than 2" } else { "BELOW the range by more than 2" };
        println!(
            "[B2] {label:78} rain {rain:6.0} mm, T {:>5} C | model s {s}: {m_s:6.1} ({}) | measured {lo:.1}-{hi:.1} [{printed}; {how}]{}",
            t_c.map_or("15*".to_string(), |t| format!("{t:.1}")),
            inside(m_s),
            if micrometer { format!(" | micrometer s 0.5: {m_05:.1} ({}), s 0.3: {m_03:.1} ({})", inside(m_05), inside(m_03)) } else { String::new() }
        );
    }
    println!("[B2] (* = T not printed by the source: 15 C used)");
    // the ceq the model uses at air CO2, against what the sources imply
    println!("[B2] ceq (mol/m3) at 400 ppm CO2: open (used) / closed (the caves' `ceq_closed`), V_calcite {:.2} cm3/mol", karst::V_CALCITE);
    for tc in [10.0, 15.0, 20.0, 25.0] {
        let tk = 273.15 + tc;
        let (open, closed) = (karst::ceq_open(tk, 4.0e-4) * 1.0e6, karst::ceq_closed(tk, 4.0e-4).ceq * 1.0e6);
        println!("[B2] T {tc:4.1} C: ceq open {open:.3} closed {closed:.3} | E_sol at 0.05 / 0.3 / 1.612 m/yr: {:.2} / {:.2} / {:.2} m/Myr", e(50.0, tc, s), e(300.0, tc, s), e(1612.0, tc, s));
    }
    for ppm in [280.0, 400.0, 1000.0, 1500.0, 4000.0] {
        let open = karst::ceq_open(293.15, ppm * 1.0e-6) * 1.0e6;
        let ee = |net: f64| net * s * open * v * 1.0e6;
        println!("[B2] 20 C at {ppm:5.0} ppm: ceq open {open:.3} mol/m3; E_sol at 0.05 / 0.3 / 1.612: {:.2} / {:.2} / {:.2} m/Myr (the lead's P2: arid ~1.6, mild ~6 at 400 and ~9 at 1500 ppm, humid ~50)", ee(0.05), ee(0.3), ee(1.612));
    }
    // Trieste: 0.015 +/- 0.01 mm/yr under 1350 mm/yr at c_inf = 0.5 ceq implies ceq
    let implied = 0.015e-3 / (1.35 * 0.5 * v);
    println!("[B2] Trieste (Cucchi 1996 via Dreybrodt & Kaufmann 2007 p. 366): 0.015 mm/yr at 1.35 m/yr and c_inf = 0.5 ceq implies ceq = {implied:.3} mol/m3; D&K's own measured ceq at 25 C: capp = 0.3 ceq = 0.17 mmol/l, so 0.57; the realm's ceq_open at 25 C, 400 ppm = {:.3}", karst::ceq_open(298.15, 4.0e-4) * 1.0e6);
    // White's Eq. [2] / Corbel: 1000 mm/yr at 1 mmol/L (ceq 1 mol/m3) and rho 2.5 g/cm3 is 40 m/Ma (Gabrovsek 2007 p. 11)
    let corbel: f64 = 1.0 * 1.0 * (100.09 / 2.5) * 1.0e-6 * 1.0e6;
    let model_v = 1.0 * 1.0 * v * 1.0e6;
    println!("[B2] White 2007 Eq. [2] / Corbel (Gabrovsek 2007 p. 11): 1000 mm/yr at 1 mmol/L, rho 2.5 g/cm3 = {corbel:.1} m/Ma (printed: 40); the same with the realm's V_calcite (rho {:.2}) = {model_v:.1} m/Ma", 100.09 / karst::V_CALCITE);
    println!("[B2] Klimchouk 2002 (karst-realm.md 2.1): exposed limestone karst 1-100 mm/ka (= m/Myr)");
    println!("[B2] the law is LINEAR in water; White 2007 / Wittmann 2024 / Szunyogh 2005: rates flatten above about 700 mm/yr (a kinetic limit on a wet surface), so the humid sky's 1.6 m/yr reads high");
    // what is asserted is the arithmetic, not a hit: E_sol is net x s x ceq x V, linear in the net water; and Corbel's 40 m/Ma
    let e1 = e(300.0, 20.0, s);
    let e2 = e(600.0, 20.0, s);
    assert!((e2 / e1 - 2.0).abs() < 1.0e-12 && e1 > 0.0);
    assert!((corbel - 40.0).abs() < 0.1, "the printed 40 m/Ma: {corbel}");
}

#[test]
#[ignore = "N=8 seed 22, ONE WATER off and on (two full plays, over an hour each): writes target/planet-cache/onewater-n8.txt"]
fn n8_seed_22_one_water_off_and_on() {
    let _g = heavy();
    let c0 = cpu_secs();
    // (11-28: ONE WATER is on by default, so the off arm puts it off by hand; the flag is still the only difference between the arms)
    let mut off = set_n(8);
    off.one_water = false;
    let (a, sa, cin_a) = played_cin(22, &off);
    let c1 = cpu_secs();
    let (b, sb, cin_b) = played_cin(22, &one_water_n(8));
    let c2 = cpu_secs();
    let mut s = String::new();
    let mut line = |t: String| {
        s.push_str(&t);
        s.push('\n');
    };
    line(format!(
        "[one water:n8] seed 22 N=8 (ground water on in both, the flag the only difference): off {sa:.0} s wall {:.0} CPU-s; on {sb:.0} s wall {:.0} CPU-s (budget 6760 x 1.35 = 9126); the start passes took {:.1} s in all ({:.1} s the most), the end passes {:.1} s",
        c1 - c0,
        c2 - c1,
        b.rows.iter().map(|x| x.one_water.secs).sum::<f64>(),
        b.rows.iter().map(|x| x.one_water.secs).fold(0.0, f64::max),
        b.water_secs.iter().sum::<f64>()
    ));
    let rel = |x: f64, y: f64| if x.abs() > 0.0 { 100.0 * (y - x) / x.abs() } else { f64::NAN };
    line("[one water:n8] EVERY EPOCH ROW THAT MOVES, off -> on (percent change in brackets):".to_string());
    let (mut sum_exh, mut sum_co2, mut sum_carb, mut sum_exh_off, mut sum_co2_off, mut sum_carb_off) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for t in 0..EPOCHS {
        let (x, y) = (&a.rows[t], &b.rows[t]);
        line(format!(
            "[one water:n8] t{t:2} {:5} land {:3} -> {:3} | relief mean {:7.1} -> {:7.1} m ({:+6.1} %) | exhumed {:9.1} -> {:9.1} m ({:+6.1} %) | CO2 consumed {:.4e} -> {:.4e} mol ({:+6.1} %) | T end {:.3} -> {:.3} K | pCO2 end {:.2} -> {:.2} ppm | carbonate laid {:.3e} -> {:.3e} mol | E mean {:6.1} -> {:6.1} m/Myr, at start {:6.1} -> {:6.1}, at end {:6.1} -> {:6.1} | load Ca {:.3e} -> {:.3e}, HCO3 {:.3e} -> {:.3e} | bare {} -> {} | rows equal beyond these: {}",
            x.sky,
            x.land_cols,
            y.land_cols,
            x.relief_mean_m,
            y.relief_mean_m,
            rel(x.relief_mean_m, y.relief_mean_m),
            x.exhumed_m,
            y.exhumed_m,
            rel(x.exhumed_m, y.exhumed_m),
            x.co2_consumed_mol as f64,
            y.co2_consumed_mol as f64,
            rel(x.co2_consumed_mol as f64, y.co2_consumed_mol as f64),
            x.t_k_end,
            y.t_k_end,
            x.p_co2_ppm_end,
            y.p_co2_ppm_end,
            x.carbonate_mol as f64,
            y.carbonate_mol as f64,
            x.denudation_mean_m_myr,
            y.denudation_mean_m_myr,
            x.e_start_mean_m_myr,
            y.e_start_mean_m_myr,
            x.e_end_mean_m_myr,
            y.e_end_mean_m_myr,
            x.load[0] as f64,
            y.load[0] as f64,
            x.load[5] as f64,
            y.load[5] as f64,
            x.bare_cols,
            y.bare_cols,
            if x.land_cols == y.land_cols && x.exhumed_m == y.exhumed_m && x.co2_consumed_mol == y.co2_consumed_mol { "land, exhumed, CO2 equal" } else { "(they move)" }
        ));
        sum_exh += y.exhumed_m;
        sum_exh_off += x.exhumed_m;
        sum_co2 += y.co2_consumed_mol as f64;
        sum_co2_off += x.co2_consumed_mol as f64;
        sum_carb += y.carbonate_mol as f64;
        sum_carb_off += x.carbonate_mol as f64;
    }
    line(format!(
        "[one water:n8] WHOLE HISTORY: exhumed {sum_exh_off:.4e} -> {sum_exh:.4e} m ({:+.2} %), CO2 consumed {sum_co2_off:.4e} -> {sum_co2:.4e} mol ({:+.2} %), carbonate laid {sum_carb_off:.4e} -> {sum_carb:.4e} mol ({:+.2} %)",
        rel(sum_exh_off, sum_exh),
        rel(sum_co2_off, sum_co2),
        rel(sum_carb_off, sum_carb)
    ));
    line("[one water:n8] THE STREAMS' WATER over the land columns (on): q_s / net by the class of the top bed (columns: crystalline, lava, carbonate, debris, evaporite), the map's land cells, the factor of the relief term against the sky's:".to_string());
    for (t, row) in b.rows.iter().enumerate() {
        let w = &row.one_water;
        let by: Vec<String> = (0..5).map(|k| format!("{} {} {:.3}", CLASS_NAMES[k], w.class_cols[k], w.class_q_net[k])).collect();
        line(format!(
            "[one water:n8] t{t:2} {:5} net {:.3} m/yr: land columns {:3}, q_s/net mean {:.3} (cells {:.3}); {} | factor {:.3} against the sky's {:.3} | carbonate tops {} at E_sol {:.2} m/Myr | dry cliffs (> 1000 m, factor < 0.1) {} | lava for the window {} (q/net {:.1e}, at a spring in the end pass {})",
            row.sky,
            b.runoff_of(0, t),
            w.land_cols,
            w.q_net_mean,
            w.cell_q_net_mean,
            by.join("; "),
            w.factor_mean,
            w.sky_factor,
            w.carbonate_cols,
            w.e_sol_m_myr,
            w.dry_cliff_cols,
            w.late_cols,
            w.late_q_net_mean,
            w.late_spring_end
        ));
    }
    line("[one water:n8] THE CLIMATE THE CAVES AND E_sol READ (on): land annual T, the air's CO2, ceq open / closed (mol/m3), E_sol at the epoch's net water:".to_string());
    for (t, row) in b.rows.iter().enumerate() {
        // (the row's ppm is p0 [bar] x 1e6; the caves and `water_start` take the air's CO2 in atm: p0 / 1.01325)
        let (tk, p_atm) = (row.zone_land_annual_k, row.p_co2_ppm * 1.0e-6 / 1.01325);
        let net = b.runoff_of(0, t);
        let open = karst::ceq_open(tk, p_atm) * 1.0e6;
        line(format!(
            "[one water:n8] t{t:2} {:5}: T land {tk:.2} K, pCO2 {:.1} ppm (the row's scale; the caves' air {:.1} ppm in atm), ceq open {open:.3} closed {:.3}, E_sol {:.2} m/Myr (net {net:.3} m/yr)",
            row.sky,
            row.p_co2_ppm,
            p_atm * 1.0e6,
            karst::ceq_closed(tk, p_atm).ceq * 1.0e6,
            net * b.set.one_water_saturation * open * karst::V_CALCITE * 1.0e-6 * 1.0e6
        ));
    }
    line("[one water:n8] THE CAVES' INFLOW SATURATION per epoch, off then on (the soil box should now hand the caves about s):".to_string());
    for t in 0..EPOCHS {
        line(format!("[one water:n8] t{t:2} off: {}", cin_a[t]));
        line(format!("[one water:n8] t{t:2} on : {}", cin_b[t]));
    }
    for (tag, r) in [("off", &a), ("on", &b)] {
        let (k, tb) = (r.karst_report(), r.tube_report());
        line(format!("[one water:n8] {tag}: PRESENT tubes {:.4} (dry {:.4}, partly {:.4}, flooded {:.4}), made {:.2}, filled {:.2}, unroofed {:.2}; cave passages {} (dry {}, at the table {}, flooded {})", tb.count, tb.dry, tb.partly, tb.flooded, tb.made, tb.filled, tb.unroofed, k.levels, k.dry, k.water_table, k.flooded));
    }
    print!("{s}");
    let _ = std::fs::write("target/planet-cache/onewater-n8.txt", &s);
    // (the checks come after the numbers are written: a two-hour play is not lost to an assertion)
    check_water(&a);
    check_water(&b);
}

/// The stands of the thick-limestone realm at one epoch, as the ground-water builder's diagnosis measured them: the head the conduit saw, the table's fall, how long a 10 m stand lasts and the capture
/// time of a 1 km fracture, medians over the limestone columns that stand above the sea at the epoch's end.
fn limestone_stands(r: &Realm, t: usize, row: &EpochRow, cache: &mut caves::Cache) -> String {
    let (area, te) = (r.area_m2(), r.set.epoch_years);
    let (mut heads, mut falls, mut tcap) = (vec![], vec![], vec![]);
    for c in 0..r.cols.len() {
        let (s0, s1) = (r.elev[t][c], r.elev[t + 1][c]);
        if r.karst_beds(c, s1).is_empty() || s1 <= 0.0 {
            continue;
        }
        let cell = r.cols[c].cell;
        let (b0, b1) = (r.karst_base_m(&r.height[t], cell), r.karst_base_m(&r.height[t + 1], cell));
        let (n0, n1) = (if t > 0 { r.table_m(t - 1, c) } else { None }, r.table_m(t, c));
        let (Some(n0), Some(n1)) = (n0, n1) else { continue };
        let _ = s0;
        let h = 0.5 * ((n0 - b0).max(0.0) + (n1 - b1).max(0.0));
        heads.push(h);
        falls.push((n0 - n1) / te * 1.0e6);
        let w = r.water_of(t, c).copied().unwrap_or_default();
        let key = caves::key_of(row.t_k, row.p_co2_ppm * 1.0e-6, w.recharge_m_yr.max(1.0e-3), h, 1000.0, area, 0.0);
        tcap.push(cache.get(&r.set.karst, &key).map_or(f64::INFINITY, |x| x.t_cap_yr));
    }
    let med = |v: &mut Vec<f64>| -> f64 {
        v.sort_by(|a, b| a.partial_cmp(b).unwrap());
        if v.is_empty() { f64::NAN } else { v[v.len() / 2] }
    };
    let (h, f, tc) = (med(&mut heads.clone()), med(&mut falls.clone()), med(&mut tcap.clone()));
    format!("{} limestone columns standing: head over base, median {h:.1} m; the table's fall {f:.1} m/Myr, so a 10 m stand lasts {:.2} Myr (dwell {:.2e} yr); capture time of a 1 km fracture {tc:.2e} yr", heads.len(), 10.0 / f.abs().max(1.0e-9), 1.0e6 * 10.0 / f.abs().max(1.0e-9))
}

/// The thick-limestone realm (the test of `realm__tests.rs`: 3 km of calcite laid on every land column four epochs from the end) with the ground water on and ONE WATER as asked; the start table of the
/// first epoch played is made again on the limestone's stack (the harness artefact of the ground-water builder's FIX=1).
fn thick_limestone(one_water: bool) -> (Realm, Vec<String>) {
    thick_limestone_arm(one_water, false)
}

/// `thick_limestone` with the picked water as an option: ONE WATER on with the mantle on and the storm by sky (`Storm::earth_by_sky`).
fn thick_limestone_arm(one_water: bool, picked: bool) -> (Realm, Vec<String>) {
    // (11-28: the arms as they were measured: the water as first built, ONE WATER by the argument, and the mantle and the storm by sky only when `picked`)
    let mut set = first_water_n(32);
    set.one_water = one_water;
    if picked {
        set.ground.mantle = true;
        set.ground.storm_by_sky = Some(ground::Storm::earth_by_sky());
    }
    set.karst.drip_p_soil_atm = Some(1.0e-2);
    let mut r = Realm::new(world_of(22), &set).expect("the realm");
    while r.t_next < EPOCHS - 4 {
        let row = r.step().expect("the epoch");
        r.rows.push(row);
    }
    let t0 = r.t_next;
    let area = r.area_m2();
    let n_mol = (3000.0 * area * 0.6 / (molar_volume(Phase::Calcite).expect("calcite") * 1.0e-6)).floor() as i64;
    let mut laid = 0;
    for c in 0..r.cols.len() {
        if r.height[t0][r.cols[c].cell] <= 0 {
            continue;
        }
        let mut layer = Layer::new(Origin::Precipitated, r.age_ka(t0 - 1)).with_texture(400, 8);
        layer.add(Phase::Calcite, n_mol).expect("calcite");
        r.cols[c].beds.push(Bed { layer, kind: Kind::Carbonate, born: t0 - 1, meta: None, no_assemblage: None });
        for (e, per) in [(El::Ca, 1i128), (El::C, 1), (El::O, 3)] {
            r.brought[e as usize] -= per * i128::from(n_mol);
        }
        laid += 1;
    }
    reground_all(&mut r, t0 - 1);
    let mut scratch = EpochRow::default();
    r.ground_epoch(t0 - 1, &mut scratch).expect("the start table again");
    r.book0 = r.book().expect("the book");
    let mut lines = vec![format!("[one water:caves] one_water {one_water}{}: 3 km of limestone laid on {laid} land columns at epoch {t0}; the ground and the end table of epoch {} made again", if picked { " (picked water: mantle on, storm by sky)" } else { "" }, t0 - 1)];
    let mut cache = caves::Cache::new();
    while r.t_next < EPOCHS {
        let t = r.t_next;
        let row = r.step().expect("the epoch");
        let k = &row.karst;
        // the limestone columns' own E this epoch (m/Myr): what the law gave them
        let mut es: Vec<f64> = (0..r.cols.len()).filter(|&c| r.height[t][r.cols[c].cell] > 0 && r.cols[c].beds.iter().any(|b| b.kind == Kind::Carbonate)).map(|c| r.iso_path(c, t).total_m / r.set.epoch_years * 1.0e6).collect();
        es.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let e_med = if es.is_empty() { f64::NAN } else { es[es.len() / 2] };
        lines.push(format!(
            "[one water:caves] e{t}: limestone cols {} at the start {} (hosts {}), passages MADE {} HELD at the end {} (flooded {} at the table {} dry {}), failed stands {}, unroofed {}, dissolved {:.3e} mol; the limestone columns' E median {e_med:.1} m/Myr ({} columns), the epoch's mean E {:.1}; one-water row: carbonate tops {} at E_sol {:.2} m/Myr; q_s/net over all land {:.3}, over the {} carbonate-topped columns {:.3}, over the {} crystalline {:.3}; book {}",
            k.limestone_cols,
            k.start_cols,
            k.hosts,
            k.new_levels,
            k.levels,
            k.flooded,
            k.water_table,
            k.dry,
            k.failed_stands,
            k.destroyed,
            k.dissolved_mol as f64,
            es.len(),
            row.denudation_mean_m_myr,
            row.one_water.carbonate_cols,
            row.one_water.e_sol_m_myr,
            row.one_water.q_net_mean,
            row.one_water.class_cols[2],
            row.one_water.class_q_net[2],
            row.one_water.class_cols[0],
            row.one_water.class_q_net[0],
            if row.book_ok && k.book_ok { "exact" } else { "BROKEN" }
        ));
        lines.push(format!("[one water:caves] e{t}: {}", limestone_stands(&r, t, &row, &mut cache)));
        lines.push(format!("[one water:caves] e{t}: {}", cin_line(&r, t, &row)));
        r.rows.push(row);
    }
    let made: u32 = r.rows.iter().skip(t0).map(|x| x.karst.new_levels).sum();
    let held = r.rows.last().map_or(0, |x| x.karst.levels);
    let unroofed: u32 = r.rows.iter().skip(t0).map(|x| x.karst.destroyed).sum();
    let bad: Vec<String> = r.rows.iter().enumerate().filter(|(_, x)| !x.water.converged).map(|(t, x)| format!("e{t} ({} rounds, imbalance {:+.1e})", x.water.outer, x.water.imbalance)).collect();
    lines.push(format!("[one water:caves] one_water {one_water}{}: over e{t0}-e{}: passages made {made}, held at the present {held}, unroofed {unroofed}; speleothem {:.3e} mol; end passes that did not close in the whole history: {}{}", if picked { " (picked water)" } else { "" }, EPOCHS - 1, r.rows.last().map_or(0, |x| x.karst.speleothem_mol) as f64, bad.len(), if bad.is_empty() { String::new() } else { format!(": {}", bad.join(", ")) }));
    (r, lines)
}

#[test]
#[ignore = "N=32 thick limestone (the lead's test), ONE WATER off against on, the first epoch's start table made again (FIX=1): writes target/planet-cache/onewater-caves.txt"]
fn n32_thick_limestone_one_water_off_and_on() {
    let _g = heavy();
    let (a, la) = thick_limestone(false);
    let (b, lb) = thick_limestone(true);
    let mut s = String::new();
    for l in la.iter().chain(lb.iter()) {
        s.push_str(l);
        s.push('\n');
    }
    print!("{s}");
    let _ = std::fs::write("target/planet-cache/onewater-caves.txt", &s);
    // (the numbers are written first)
    for r in [&a, &b] {
        for row in r.rows.iter().skip(EPOCHS - 4) {
            assert!(row.book_ok && row.karst.book_ok, "the book broke at epoch {}", row.t);
        }
        assert!(r.book().expect("the book").same(&r.book0).is_ok());
    }
}

#[test]
#[ignore = "N=32 thick limestone with the PICKED water (ONE WATER on, mantle on, storm by sky), the first epoch's start table made again: writes target/planet-cache/onewater-caves-c.txt"]
fn n32_thick_limestone_the_picked_water() {
    let _g = heavy();
    let (c, lc) = thick_limestone_arm(true, true);
    let mut s = String::new();
    for l in &lc {
        s.push_str(l);
        s.push('\n');
    }
    print!("{s}");
    let _ = std::fs::write("target/planet-cache/onewater-caves-c.txt", &s);
    for row in c.rows.iter().skip(EPOCHS - 4) {
        assert!(row.book_ok && row.karst.book_ok, "the book broke at epoch {}", row.t);
    }
    assert!(c.book().expect("the book").same(&c.book0).is_ok());
}

#[test]
#[ignore = "scan: SEEDS (comma list, default 25,29) at N (default 32): the present's tubes with ONE WATER off against on (and the ground water off for the old realm), the young lava's water and E in the present's window; writes target/planet-cache/onewater-tubes.txt (-n<N> for another N)"]
fn n32_seeds_tubes_one_water_off_and_on() {
    let _g = heavy();
    let seeds: Vec<u32> = std::env::var("SEEDS").unwrap_or_else(|_| "25,29".to_string()).split(',').filter_map(|s| s.trim().parse().ok()).collect();
    let n: i32 = std::env::var("N").ok().and_then(|s| s.parse().ok()).unwrap_or(32);
    // PICKED=1: only the picked water's arm (ONE WATER on, the mantle on, the storm by sky) -> target/planet-cache/onewater-tubes-c.txt
    let picked = std::env::var("PICKED").map_or(false, |v| v != "0");
    let out = if picked { "target/planet-cache/onewater-tubes-c.txt".to_string() } else if n == 32 { "target/planet-cache/onewater-tubes.txt".to_string() } else { format!("target/planet-cache/onewater-tubes-n{n}.txt") };
    let mut s = String::new();
    let mut line = |t: String, s: &mut String| {
        println!("{t}");
        s.push_str(&t);
        s.push('\n');
    };
    for seed in seeds {
        // (11-28: the arms as they were measured, put by hand now that the water is the default: the old realm has no ground water and no ONE WATER; the two middle
        // arms are the water as first built (the mantle off, the one storm) with ONE WATER off and on; the picked arm is the default water)
        let mut plain = set_n(n);
        plain.ground.on = false;
        plain.one_water = false;
        let mut first_on = first_water_n(n);
        first_on.one_water = true;
        let mut picked_set = one_water_n(n);
        picked_set.ground.mantle = true;
        picked_set.ground.storm_by_sky = Some(ground::Storm::earth_by_sky());
        let arms: Vec<(&str, Settings)> = if picked {
            vec![("ground water on, ONE WATER on, PICKED water (mantle on, storm by sky)", picked_set)]
        } else {
            vec![("ground water off (the old realm)", plain), ("ground water on, one water off", first_water_n(n)), ("ground water on, ONE WATER on", first_on)]
        };
        for (name, set) in arms {
            // (the picked arm: a shadow variant of the realm's own laws keeps the record of any end pass that does not close, for the solver's replay: `SHADOW_DUMP`)
            if picked {
                let mut v = Variant::new("real-C".into(), true, ground::Storm::default());
                v.by_sky = Some(ground::Storm::earth_by_sky());
                shadow_install(vec![v]);
            }
            let (r, secs) = played(seed, &set);
            if picked {
                let _ = shadow_take();
            }
            let (tb, k) = (r.tube_report(), r.karst_report());
            line(
                format!(
                    "[one water:tubes] seed {seed} N={n} {name} ({secs:.0} s): PRESENT tubes held {:.4} (dry {:.4}, partly {:.4}, flooded {:.4}), {:.3} km; made {:.2} filled {:.2} unroofed {:.2}; young (under {:.1} Myr) {:.4}; passages {}; the last epoch's land plume lava columns {}",
                    tb.count, tb.dry, tb.partly, tb.flooded, tb.length_km, tb.made, tb.filled, tb.unroofed, tb.young_myr, tb.young, k.levels, r.rows.last().map_or(0, |x| x.tubes.by_setting[0])
                ),
                &mut s,
            );
            // the columns that hold lava for the present's window: the water they shed, E in the window, how long a 2 m roof lasts, and the end pass's spring flag
            let t = EPOCHS - 1;
            let (mut n, mut e_sum, mut q_sum) = (0u32, 0.0f64, 0.0f64);
            for c in 0..r.cols.len() {
                if r.tube_window_yr[c] <= 0.0 || r.tube_e_late_m_yr[c] <= 0.0 {
                    continue;
                }
                n += 1;
                e_sum += r.tube_e_late_m_yr[c] * 1.0e6;
                let net = r.runoff_of(c, t);
                let (q_late, spring) = match (r.start_water.get(t), r.water_of(t, c)) {
                    (Some(sw), Some(w)) => (sw.late[c].map_or(f64::NAN, |l| l.1 / net), w.spring),
                    (_, w) => (f64::NAN, w.map_or(false, |w| w.spring)),
                };
                q_sum += if q_late.is_finite() { q_late } else { 0.0 };
                let e = r.tube_e_late_m_yr[c] * 1.0e6;
                line(
                    format!(
                        "[one water:tubes] seed {seed} {name}: column {c} (relief {:.0} m, window {:.2} Myr): E in the window {e:.2} m/Myr (E in the epoch {:.1}), a 2 m roof lasts {:.2e} yr; the lava's own water q/net {q_late:.2e}; end pass: spring {spring}; its tubes {}",
                        r.relief[t][c],
                        r.tube_window_yr[c] * 1.0e-6,
                        r.tube_e_m_yr[c] * 1.0e6,
                        2.0 / (e * 1.0e-6).max(1.0e-30),
                        r.cols[c].tubes.iter().map(|t| format!("{:.3} ({:?})", t.count, t.state)).collect::<Vec<_>>().join(", ")
                    ),
                    &mut s,
                );
            }
            line(format!("[one water:tubes] seed {seed} {name}: {n} columns with lava in the present's window: E in the window {:.2} m/Myr mean; q/net {:.2e} mean", e_sum / f64::from(n.max(1)), q_sum / f64::from(n.max(1))), &mut s);
            // the lava-topped land columns of the epoch: the stream runoff over them (springs counted) and their E
            if let Some(sw) = r.start_water.get(t) {
                let (mut m, mut qs, mut es_) = (0u32, 0.0f64, 0.0f64);
                for c in 0..r.cols.len() {
                    if r.height[t][r.cols[c].cell] > 0 && r.cols[c].beds.last().map_or(false, |b| b.kind == Kind::Flow) && sw.late[c].is_none() {
                        m += 1;
                        qs += sw.q_col[c] / r.runoff_of(c, t);
                        es_ += r.iso_path(c, t).total_m / r.set.epoch_years * 1.0e6;
                    }
                }
                line(format!("[one water:tubes] seed {seed} {name}: {m} other lava-topped land columns at the epoch's start: q_s/net {:.3} (springs counted), E {:.1} m/Myr mean", qs / f64::from(m.max(1)), es_ / f64::from(m.max(1))), &mut s);
            }
            if set.ground.on {
                let bad: Vec<String> = r.rows.iter().enumerate().filter(|(_, x)| !x.water.converged).map(|(t, x)| format!("e{t} ({} rounds, imbalance {:+.1e})", x.water.outer, x.water.imbalance)).collect();
                line(format!("[one water:tubes] seed {seed} {name}: end passes that did not close in the whole history: {}{}", bad.len(), if bad.is_empty() { String::new() } else { format!(": {}", bad.join(", ")) }), &mut s);
            }
            let _ = std::fs::write(&out, &s);
            if set.one_water && !picked {
                check_water(&r);
            }
        }
    }
    let _ = std::fs::write(&out, &s);
}

// ---------------------------------------------------------------------------
// THE MANTLE AND THE STORM: variants of the ground water's laws on the same history (`shadow_hook`, called by `Realm::ground_epoch`)
// ---------------------------------------------------------------------------
//
// The ground water does not move the epoch rows (ONE WATER off), so the history of one play is every variant's history. `Realm::ground_epoch` calls
// `shadow_hook` after its own pass; when a test has installed variants (this thread's `SHADOW`), the hook runs the ground-water pass of each variant on the
// same ground, the same stacks and the same sky (`Realm::ground_pass_with`, each variant warm-starting from its own last head) and keeps the epoch's row.

use std::cell::RefCell;

/// One variant of the laws: the mantle on or off, the storm.
#[derive(Clone, Debug)]
struct Variant {
    name: String,
    mantle: bool,
    storm: ground::Storm,
    /// The storm of each sky (`ground::Set::storm_by_sky`; None: the one `storm`).
    by_sky: Option<[ground::Storm; 3]>,
    /// The Newton rounds at most (None: the realm's own `Numerics`), and the first epoch the variant runs at.
    max_newton: Option<usize>,
    from: usize,
}

impl Variant {
    fn new(name: String, mantle: bool, storm: ground::Storm) -> Variant {
        Variant { name, mantle, storm, by_sky: None, max_newton: None, from: 0 }
    }
}

/// Per rock class and mantle flag: columns, land cells, sum of the cells' overland share, sum of the cells' stream runoff over the net water, springs.
#[derive(Clone, Copy, Debug, Default)]
struct ClassStat {
    cols: u32,
    cells: u32,
    shed_sum: f64,
    q_net_sum: f64,
    springs: u32,
}

/// An epoch's ground water as the benchmark reads it (`WaterRow`'s numbers, recomputed from the pass).
#[derive(Clone, Debug)]
struct ShadowRow {
    land: u32,
    springs: u32,
    depth_mean: f64,
    p10: f64,
    p50: f64,
    p90: f64,
    fan: [f64; 11],
    net: f64,
    recharge_mean: f64,
    runoff_mean: f64,
    recharge_m3: f64,
    springs_m3: f64,
    coast_m3: f64,
    imbalance: f64,
    bfi: f64,
    wtr_gt1: f64,
    mantle_cols: u32,
    land_cols: u32,
    secs: f64,
    outer: usize,
    converged: bool,
    resid_m: f64,
    rescued: bool,
    hash: u64,
    cls: [[ClassStat; 2]; 5],
}

struct Shadow {
    variants: Vec<Variant>,
    warm: Vec<Vec<f64>>,
    rows: Vec<Vec<ShadowRow>>,
}

thread_local! {
    static SHADOW: RefCell<Option<Shadow>> = const { RefCell::new(None) };
}

fn shadow_install(variants: Vec<Variant>) {
    let n = variants.len();
    SHADOW.with(|s| *s.borrow_mut() = Some(Shadow { variants, warm: vec![Vec::new(); n], rows: vec![Vec::new(); n] }));
}

fn shadow_take() -> Shadow {
    SHADOW.with(|s| s.borrow_mut().take()).expect("shadow variants were installed")
}

pub(super) fn shadow_hook(r: &Realm, t: usize, height: &[i16]) {
    // (the springs test's own hook, `springs_hook`: it only reads, and returns at once where no run was installed)
    springs_hook(r, t, height);
    // (the hillslope test's hook, `hillslope_hook`: the same)
    hillslope_hook(r, t, height);
    SHADOW.with(|cell| {
        let mut guard = cell.borrow_mut();
        let Some(sh) = guard.as_mut() else { return };
        for vi in 0..sh.variants.len() {
            let v = sh.variants[vi].clone();
            if t < v.from {
                continue;
            }
            let mut set = r.set.ground.clone();
            set.mantle = v.mantle;
            set.storm = v.storm;
            set.storm_by_sky = v.by_sky;
            if let Some(n) = v.max_newton {
                set.numerics.max_newton = n;
            }
            let clock = Instant::now();
            let warm = if sh.warm[vi].len() == N { Some(&sh.warm[vi][..]) } else { None };
            let pass = r.ground_pass_with(&set, t, height, false, warm);
            let secs = clock.elapsed().as_secs_f64();
            sh.warm[vi] = pass.sol.head_m.clone();
            dump_pass(&format!("end-{}-t{t}", v.name.replace('/', "_")), &pass);
            let row = shadow_row(r, &set, height, &pass, secs);
            sh.rows[vi].push(row);
        }
    });
}

/// The row of a pass, from `Realm::ground_epoch`'s own arithmetic (the stream distances and the water-table ratio included).
fn shadow_row(r: &Realm, set: &ground::Set, height: &[i16], p: &Pass, secs: f64) -> ShadowRow {
    let net = p.net;
    let sol = &p.sol;
    let n_cols = r.cols.len();
    let drain = drain_map(height, net, &r.set);
    let dist = distance_to_water(height, &drain.area, r.set.river_km2);
    let radius = r.set.relief_radius_km;
    let blk = r.set.grid_n.max(1);
    let (mut depths, mut springs, mut runoff_sum) = (Vec::new(), 0u32, 0.0f64);
    let mut cls = [[ClassStat::default(); 2]; 5];
    for c in 0..n_cols {
        if p.z[r.cols[c].cell] > 0.0 {
            cls[class_of(p.top[c])][usize::from(p.top[c].is_mantle())].cols += 1;
        }
    }
    for cell in 0..N {
        if p.z[cell] > 0.0 {
            let c = p.block[cell] as usize;
            depths.push(if sol.spring[cell] { 0.0 } else { (p.z[cell] - sol.head_m[cell]).max(0.0) });
            springs += u32::from(sol.spring[cell]);
            runoff_sum += net * p.shed[c];
            let st = &mut cls[class_of(p.top[c])][usize::from(p.top[c].is_mantle())];
            st.cells += 1;
            st.shed_sum += p.shed[c];
            st.q_net_sum += (net * p.shed[c] + sol.spring_m3_yr[cell] / 1.0e6) / net.max(1.0e-300);
            st.springs += u32::from(sol.spring[cell]);
        }
    }
    let nl = depths.len().max(1) as f64;
    let fan = ground::fan_bins(&depths);
    depths.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let (mut gt1, mut lt1, mut mantle_cols, mut land_cols) = (0u32, 0u32, 0u32, 0u32);
    for c in 0..n_cols {
        let cell = r.cols[c].cell;
        let zc = p.z[cell];
        if zc <= 0.0 {
            continue;
        }
        land_cols += 1;
        mantle_cols += u32::from(p.top[c].is_mantle());
        let recharge = net * (1.0 - p.shed[c]);
        let relief = relief_in(height, cell, radius);
        let (x0, y0) = ((cell as i32 % W) / blk * blk, (cell as i32 / W) / blk * blk);
        let (mut sd, mut k) = (0.0f64, 0.0f64);
        for yy in y0..(y0 + blk).min(H) {
            for xx in x0..(x0 + blk).min(W) {
                sd += f64::from(dist[(yy * W + xx) as usize]);
                k += 1.0;
            }
        }
        let l_m = 4.0 * 1000.0 * sd / k.max(1.0);
        if relief >= 1.0 && l_m > 0.0 && recharge > 0.0 {
            let wtr = ground::wtr(recharge, l_m, p.profs[c].cum_t(set.d_max_m), 1.0, relief, 8.0);
            if wtr.is_finite() {
                if wtr > 1.0 {
                    gt1 += 1;
                } else {
                    lt1 += 1;
                }
            }
        }
    }
    let overland_m3 = runoff_sum * 1.0e6;
    ShadowRow {
        land: depths.len() as u32,
        springs,
        depth_mean: depths.iter().sum::<f64>() / nl,
        p10: ground::quantile(&depths, 0.1),
        p50: ground::quantile(&depths, 0.5),
        p90: ground::quantile(&depths, 0.9),
        fan,
        net,
        recharge_mean: sol.recharge_m3_yr / 1.0e6 / nl,
        runoff_mean: runoff_sum / nl,
        recharge_m3: sol.recharge_m3_yr,
        springs_m3: sol.springs_m3_yr,
        coast_m3: sol.coast_total_m3_yr,
        imbalance: sol.imbalance(),
        bfi: if sol.springs_m3_yr + overland_m3 > 0.0 { sol.springs_m3_yr / (sol.springs_m3_yr + overland_m3) } else { f64::NAN },
        wtr_gt1: f64::from(gt1) / f64::from((gt1 + lt1).max(1)),
        mantle_cols,
        land_cols,
        secs,
        outer: sol.outer,
        converged: sol.converged,
        resid_m: sol.resid_m,
        rescued: sol.rescued,
        hash: head_hash(p),
        cls,
    }
}

/// The twelve variants of the benchmark: the mantle off and on, each under the exponential storm of mean 5 (today), the exponential of Dunkerley's two wet-hour
/// means (1.43 and 2.12 mm/h) and Weibull 0.6 (Kaczmarska et al. 2014) at those two means and at 5.
fn mantle_variants() -> Vec<Variant> {
    let storms = [(5.0, 1.0), (1.43, 1.0), (2.12, 1.0), (1.43, 0.6), (2.12, 0.6), (5.0, 0.6)];
    let mut v = Vec::new();
    for mantle in [false, true] {
        for (mean, shape) in storms {
            v.push(Variant::new(format!("{}/{}{:.2}", if mantle { "mantle" } else { "bare" }, if shape == 1.0 { "exp" } else { "W0.6-" }, mean), mantle, ground::Storm { mean_mm_h: mean, shape }));
        }
    }
    v
}

/// Fan et al. 2013's depth-to-table bins as printed in the GROUND WATER BUILT entry (Table S3, the ranges of its two models), percent of the land.
const FAN_PRINTED: [&str; 11] = ["14.5-15.7", "1.8-2.2", "5.3-6.3", "5.6-6.9", "5.0", "7.2", "11.7", "13.9-14.1", "14.4-14.7", "12.7-15.0", "3.6-5.3"];

#[test]
#[ignore = "N=8 seed 22: ONE play (ground water on, ONE WATER off, mantle off) and the ground-water pass of 12 variants (mantle off / on x six storms) run at each epoch on the same stacks and ground; writes target/planet-cache/mantle-n8.txt"]
fn n8_seed_22_the_mantle_and_the_storm_on_one_history() {
    let _g = heavy();
    let n = std::env::var("N").ok().and_then(|v| v.parse::<i32>().ok()).unwrap_or(8);
    let variants = mantle_variants();
    shadow_install(variants.clone());
    let (real, secs) = played(22, &set_n(n));
    let sh = shadow_take();
    let mut out = String::new();
    let mut line = |t: String| {
        out.push_str(&t);
        out.push('\n');
    };
    line(format!("[mantle:n{n}] seed 22 N={n}: ONE play of the history (ground water on, ONE WATER off, mantle off), {secs:.0} s wall; the other variants' ground-water pass was run at each epoch on that play's own stacks, ground and sky (a variant's pass is what the pass of a play with that law would be: the ground water does not move the epoch rows, ONE WATER being off), each warm-starting from its own last head"));
    line(format!("[mantle:n{n}] real play's own passes: {:.1} s in all", real.water_secs.iter().sum::<f64>()));
    // the check of the harness: the variant that is the real play's laws gives the real play's rows
    let base = sh.variants.iter().position(|v| !v.mantle && v.storm.shape == 1.0 && v.storm.mean_mm_h == 5.0).expect("the baseline variant");
    let mut worst = 0.0f64;
    for t in 0..EPOCHS {
        let (w, b) = (&real.rows[t].water, &sh.rows[base][t]);
        assert_eq!((w.land_cells, w.spring_cells), (b.land, b.springs), "epoch {t}: the baseline variant is not the real pass");
        worst = worst.max((w.depth_mean_m - b.depth_mean).abs()).max((w.bfi - b.bfi).abs() * 1.0e3).max((w.recharge_m3_yr / b.recharge_m3 - 1.0).abs() * 1.0e6);
    }
    line(format!("[mantle:n{n}] the baseline variant (mantle off, exponential of 5 mm/h) against the real play's rows over the {EPOCHS} epochs: same land cells and spring cells every epoch; worst difference {worst:.2e} (depth mean m, BFI x 1e3, recharge x 1e6)"));
    line(format!("[mantle:n{n}] compared with: Fan et al. 2013 Table S3 bins (% of land, 0 / 0-.25 / .25-1 / 1-2 / 2-3 / 3-5 / 5-10 / 10-20 / 20-40 / 40-100 / >100 m): {}; Beck et al. 2013 baseflow-index medians 0.49 (desert) to 0.77 (rainforest); Rutledge & Mesko 1996, 72 Appalachian basins: median 0.67, range 0.32-0.94", FAN_PRINTED.join(" / ")));
    for (vi, v) in sh.variants.iter().enumerate() {
        line(format!("[mantle:n{n}] ===== variant {} (mantle {}, storm mean {} mm/h shape {}) =====", v.name, v.mantle, v.storm.mean_mm_h, v.storm.shape));
        for (t, b) in sh.rows[vi].iter().enumerate() {
            line(format!(
                "[mantle:n{n}] {} t{t:2} {:5} land {:5} springs {:5} ({:4.1} %): depth mean {:6.1} p10 {:5.1} p50 {:6.1} p90 {:6.1} m | Fan bins % {:?} | recharge {:.3} overland {:.3} of net {:.3} m/yr | springs {:.2e} shore {:.2e} of {:.2e} m3/yr (imbalance {:.1e}) BFI {:.2} | WTR>1 {:.0} % | mantle on {}/{} land cols | {} Picard {:.1} s conv {}",
                v.name,
                real.rows[t].sky,
                b.land,
                b.springs,
                100.0 * f64::from(b.springs) / f64::from(b.land.max(1)),
                b.depth_mean,
                b.p10,
                b.p50,
                b.p90,
                b.fan.iter().map(|x| (x * 10.0).round() / 10.0).collect::<Vec<_>>(),
                b.recharge_mean,
                b.runoff_mean,
                b.net,
                b.springs_m3,
                b.coast_m3,
                b.recharge_m3,
                b.imbalance,
                b.bfi,
                100.0 * b.wtr_gt1,
                b.mantle_cols,
                b.land_cols,
                b.outer,
                b.secs,
                b.converged
            ));
        }
    }
    // the summary: per variant, over the 24 epochs (mean) and at the last (the present)
    line(format!("[mantle:n{n}] ===== SUMMARY: per variant, the mean over the epochs whose pass converged | the last epoch (the present, {}) =====", real.rows[EPOCHS - 1].sky));
    for (vi, v) in sh.variants.iter().enumerate() {
        for (t, b) in sh.rows[vi].iter().enumerate() {
            if !b.converged {
                line(format!("[mantle:n{n}] NOT CONVERGED (left out of the means): {} epoch {t} ({}): {} Newton rounds, scaled residual {:.2e} m, imbalance {:.2e}, {:.1} s", v.name, real.rows[t].sky, b.outer, b.resid_m, b.imbalance, b.secs));
            }
        }
    }
    line(format!("[mantle:n{n}] {:<16} {:>9} {:>7} {:>22} {:>7} {:>9} {:>7} | {:>9} {:>7} {:>22} {:>7} {:>9} {:>7}", "variant", "spring %", "BFI", "depth mean p50 p90 m", "WTR>1 %", "overland", "s/pass", "spring %", "BFI", "depth mean p50 p90 m", "WTR>1 %", "overland", "mantle cols"));
    for (vi, v) in sh.variants.iter().enumerate() {
        let rows = &sh.rows[vi];
        // (a pass that did not converge, the Newton rounds' cap reached, is no steady state: it is left out of the means and listed below)
        let ok: Vec<&ShadowRow> = rows.iter().filter(|b| b.converged).collect();
        let m = |f: &dyn Fn(&ShadowRow) -> f64| ok.iter().map(|b| f(b)).filter(|x| x.is_finite()).sum::<f64>() / ok.len().max(1) as f64;
        let last = rows.last().expect("a row");
        let sp = |b: &ShadowRow| 100.0 * f64::from(b.springs) / f64::from(b.land.max(1));
        line(format!(
            "[mantle:n{n}] {:<16} {:>9.1} {:>7.2} {:>7.0} {:>6.0} {:>7.0} {:>7.0} {:>9.3} {:>7.1} | {:>9.1} {:>7.2} {:>7.1} {:>6.1} {:>7.0} {:>7.0} {:>9.3} {:>7}",
            v.name,
            m(&sp),
            m(&|b| b.bfi),
            m(&|b| b.depth_mean),
            m(&|b| b.p50),
            m(&|b| b.p90),
            m(&|b| 100.0 * b.wtr_gt1),
            m(&|b| b.runoff_mean),
            m(&|b| b.secs),
            sp(last),
            last.bfi,
            last.depth_mean,
            last.p50,
            last.p90,
            100.0 * last.wtr_gt1,
            last.runoff_mean,
            last.mantle_cols
        ));
    }
    // the same by sky (the epochs of each sky: humid, mild, arid), the springs' share and the BFI
    for sky in ["humid", "mild", "arid"] {
        let ts: Vec<usize> = (0..EPOCHS).filter(|&t| real.rows[t].sky.eq_ignore_ascii_case(sky)).collect();
        if ts.is_empty() {
            continue;
        }
        line(format!("[mantle:n{n}] ----- {sky} epochs {ts:?}: mean springs % | BFI | depth mean m | overland m/yr of net -----"));
        for (vi, v) in sh.variants.iter().enumerate() {
            let tok: Vec<usize> = ts.iter().copied().filter(|&t| sh.rows[vi][t].converged).collect();
            let mean = |f: &dyn Fn(&ShadowRow) -> f64| tok.iter().map(|&t| f(&sh.rows[vi][t])).filter(|x| x.is_finite()).sum::<f64>() / tok.len().max(1) as f64;
            line(format!(
                "[mantle:n{n}] {:<16} {:>6.1} % {:>6.2} {:>7.1} {:>7.3} of {:.3}",
                v.name,
                mean(&|b| 100.0 * f64::from(b.springs) / f64::from(b.land.max(1))),
                mean(&|b| b.bfi),
                mean(&|b| b.depth_mean),
                mean(&|b| b.runoff_mean),
                mean(&|b| b.net)
            ));
        }
    }
    // BENCHMARK 2, on the map: the overland share and the stream runoff (the overland plus the springs' water over the net water) by the class of the top bed,
    // the columns with and without a mantle, by sky: cell-weighted means over the epochs of the sky
    for sky in ["humid", "mild", "arid"] {
        let ts: Vec<usize> = (0..EPOCHS).filter(|&t| real.rows[t].sky.eq_ignore_ascii_case(sky)).collect();
        if ts.is_empty() {
            continue;
        }
        line(format!("[mantle:n{n}] ----- BY CLASS, {sky} epochs: land cells, overland share, stream runoff q_s / net (overland + springs), springs % of the cells -----"));
        for (vi, v) in sh.variants.iter().enumerate() {
            let mut txt = String::new();
            for k in 0..5 {
                for mf in 0..2 {
                    let (mut cells, mut shed, mut q, mut sp) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
                    for &t in ts.iter().filter(|&&t| sh.rows[vi][t].converged) {
                        let st = &sh.rows[vi][t].cls[k][mf];
                        cells += f64::from(st.cells);
                        shed += st.shed_sum;
                        q += st.q_net_sum;
                        sp += f64::from(st.springs);
                    }
                    if cells > 0.0 {
                        txt.push_str(&format!(" | {}{} {:.0} cells: shed {:.3} q {:.3} spr {:.0} %", CLASS_NAMES[k], if mf == 1 { "+mantle" } else { "" }, cells / ts.iter().filter(|&&t| sh.rows[vi][t].converged).count().max(1) as f64, shed / cells, q / cells, 100.0 * sp / cells));
                    }
                }
            }
            line(format!("[mantle:n{n}] {:<16}{txt}", v.name));
        }
    }
    // COST: seconds per pass, mantle off against on
    for (tag, on) in [("mantle off", false), ("mantle on", true)] {
        let v: Vec<f64> = sh.variants.iter().enumerate().filter(|(_, x)| x.mantle == on).flat_map(|(vi, _)| sh.rows[vi].iter().map(|b| b.secs)).collect();
        line(format!("[mantle:n{n}] COST {tag}: {:.2} s per pass on average, {:.2} s the largest, over {} passes (one thread; the realm's own pass includes the column rocks and the solve)", v.iter().sum::<f64>() / v.len() as f64, v.iter().cloned().fold(0.0, f64::max), v.len()));
    }
    print!("{out}");
    let _ = std::fs::write(format!("target/planet-cache/mantle-n{n}.txt"), &out);
    // (the harness checks come after the numbers are written)
    for (vi, v) in sh.variants.iter().enumerate() {
        for (t, b) in sh.rows[vi].iter().enumerate() {
            // (a pass that hit the Newton cap is listed in the output and is no steady state: its balance is not asserted)
            if b.converged {
                assert!(b.imbalance.abs() < 1.0e-6, "variant {} epoch {t}: the water does not balance ({:e})", v.name, b.imbalance);
            }
        }
    }
}

/// The realm at N with the ground water and the weathered mantle on.
fn mantle_n(n: i32) -> Settings {
    let mut s = set_n(n);
    s.ground.mantle = true;
    s
}

#[test]
fn n32_the_mantle_is_a_law_of_the_water_only_its_layers_follow_the_soil_rule_and_a_shadow_pass_is_a_real_play() {
    let _g = heavy();
    // A: the mantle off, with the shadow passes of two variants that have it on; B: the mantle on (a real play); C: on, under a Weibull storm
    shadow_install(vec![
        Variant::new("mantle/exp5.00".into(), true, ground::Storm::default()),
        Variant::new("mantle/W0.6-1.43".into(), true, ground::Storm { mean_mm_h: 1.43, shape: 0.6 }),
    ]);
    // (11-28: the water is the default, so the three arms are built by hand as they were: the ground water alone, ONE WATER off (it is the consumer that moves the
    // erosion, and with it the rows would differ beyond the water), no storm by sky (the arm's own one storm), the mantle off in A and on in B and C. With the defaults
    // `set_n(32)` and `mantle_n(32)` were the same settings and the "rows differ" the test reported was the timing in two plays of one realm)
    let arm = |mantle: bool| {
        let mut s = set_n(32);
        s.one_water = false;
        s.ground.storm_by_sky = None;
        s.ground.mantle = mantle;
        s
    };
    let (a, _) = played(22, &arm(false));
    let sh = shadow_take();
    let (b, secs_b) = played(22, &arm(true));
    let mut wb = arm(true);
    wb.ground.storm = ground::Storm { mean_mm_h: 1.43, shape: 0.6 };
    let (c, _) = played(22, &wb);
    check_water(&b);
    check_water(&c);
    // the mantle is the water's law: the epoch rows are the same but the water, the air, the caves and the tubes
    for t in 0..EPOCHS {
        for (tag, r) in [("mantle", &b), ("mantle + Weibull storm", &c)] {
            let (x, y) = (without_water(&a.rows[t]), without_water(&r.rows[t]));
            assert!(x == y, "epoch {t}: the rows differ beyond the water, the air, the caves and the tubes ({tag})");
        }
    }
    // a shadow pass is the pass of a real play with that law: the same land, springs, depths and flows to the bit
    for (vi, real) in [(0usize, &b), (1usize, &c)] {
        for t in 0..EPOCHS {
            let (w, s) = (&real.rows[t].water, &sh.rows[vi][t]);
            assert_eq!((w.land_cells, w.spring_cells), (s.land, s.springs), "variant {vi} epoch {t}");
            assert_eq!(w.depth_mean_m.to_bits(), s.depth_mean.to_bits(), "variant {vi} epoch {t}: depth mean");
            assert_eq!(w.recharge_m3_yr.to_bits(), s.recharge_m3.to_bits(), "variant {vi} epoch {t}: recharge");
            assert_eq!(w.springs_m3_yr.to_bits(), s.springs_m3.to_bits(), "variant {vi} epoch {t}: springs");
            assert_eq!(w.wtr_gt1_share.to_bits(), s.wtr_gt1.to_bits(), "variant {vi} epoch {t}: WTR");
        }
    }
    // the layers: over every column and epoch, the mantle is there exactly where denude's soil rule and the zone say, and the beds under it are the old ones
    let zone_kauai = denude::ZONE_KAUAI_TYPICAL_M;
    let (mut with_mantle, mut crystalline_soil, mut lava_clay, mut lava_soil) = (0u32, 0u32, 0u32, 0u32);
    for t in 0..EPOCHS {
        for c in 0..b.cols.len() {
            let (mine, beds) = (b.ground_rocks(c, t), a.ground_rocks(c, t));
            assert_eq!(beds.len() + mine.iter().take_while(|r| r.lith.is_mantle()).count(), mine.len(), "the beds under the mantle are the old ones");
            let n_m = mine.len() - beds.len();
            for (x, y) in mine[n_m..].iter().zip(beds.iter()) {
                assert_eq!((x.lith, x.age_yr.to_bits(), x.th_m.to_bits(), x.porosity.to_bits()), (y.lith, y.age_yr.to_bits(), y.th_m.to_bits(), y.porosity.to_bits()));
            }
            let land = b.height[t][b.cols[c].cell] > 0;
            let top = beds.first();
            let want_soil = land && top.is_some() && {
                let p = b.iso_path_cut(c, t, None);
                let years: f64 = p.years.iter().sum();
                let (e_mean, e_end) = (p.total_m / years, *p.e_win_m_yr.last().unwrap());
                e_mean < denude::SOIL_P0_M_YR && denude::steady_soil_m(e_end) > 0.0 && p.relief_m.last().copied().unwrap_or(0.0) > 0.0
            };
            match top.map(|r| r.lith) {
                Some(Lith::Crystalline) if want_soil => {
                    crystalline_soil += 1;
                    assert_eq!(mine[..2].iter().map(|r| r.lith).collect::<Vec<_>>(), vec![Lith::Saprolite, Lith::Fissured], "column {c} epoch {t}");
                    let zone = mine[0].th_m;
                    assert!(zone > 0.0 && zone <= zone_kauai + 1.0e-9, "the saprolite is the zone, at most denude's own 18.3 m: {zone}");
                    assert_eq!(mine[1].th_m, 37.5);
                }
                Some(Lith::Basalt) if want_soil => {
                    lava_soil += 1;
                    if n_m == 1 {
                        lava_clay += 1;
                        assert_eq!(mine[0].lith, Lith::LavaClay);
                    } else {
                        assert_eq!(n_m, 0);
                    }
                }
                _ => assert_eq!(n_m, 0, "column {c} epoch {t} (land {land}, soil {want_soil}, top {:?}): a mantle where the rule gives none", top.map(|r| r.lith)),
            }
            with_mantle += u32::from(n_m > 0);
        }
    }
    println!("[mantle] seed 22 N=32: {with_mantle} column-epochs carry a mantle ({crystalline_soil} crystalline, {lava_clay} lava clay of {lava_soil} lava tops that carry a soil); the mantle-on play {secs_b:.1} s wall, its passes {:.2} s in all (mantle off: {:.2} s)", b.water_secs.iter().sum::<f64>(), a.water_secs.iter().sum::<f64>());
    assert!(crystalline_soil > 0, "no crystalline column carries a mantle: the test is empty");
    // the runoff the rivers read (`runoff_split`) is the pass's own, column by column, at the last epoch
    let t = EPOCHS - 1;
    for c in 0..b.cols.len() {
        if b.water[t][c].z_m > 0.0 {
            let (s, w) = (b.runoff_split(c, t), &b.water[t][c]);
            assert!((s.overland_m_yr - w.runoff_m_yr).abs() < 1.0e-12 && (s.recharge_m_yr - w.recharge_m_yr).abs() < 1.0e-12, "column {c}");
        }
    }
}

#[test]
fn the_mantle_off_ground_rocks_are_the_beds_and_the_split_is_the_old_one() {
    let _g = heavy();
    // (11-28: the mantle is on by default, so the mantle-off realm of this test is built with it put off by hand)
    let mut off = set_n(32);
    off.ground.mantle = false;
    let (r, _) = played(22, &off);
    assert!(!r.set.ground.mantle);
    for t in [0usize, 7, EPOCHS - 1] {
        for c in 0..r.cols.len() {
            let rocks = r.ground_rocks(c, t);
            assert_eq!(rocks.len(), r.cols[c].beds.len());
            assert!(rocks.iter().all(|x| !x.lith.is_mantle()));
        }
    }
}

#[test]
#[ignore = "scan: SEEDS (comma list, default 22,25,29) at N (default 32): the lava a plume laid in the present's window, its resurfacing time (a flow unit over the rate of rise) and what the soil law and the mantle say of it; prints"]
fn scan_the_present_s_young_lava_resurfacing_time_and_its_mantle() {
    let _g = heavy();
    let n = std::env::var("N").ok().and_then(|v| v.parse::<i32>().ok()).unwrap_or(32);
    let seeds: Vec<u32> = std::env::var("SEEDS").unwrap_or_else(|_| "22,25,29".to_string()).split(',').filter_map(|x| x.trim().parse().ok()).collect();
    for seed in seeds {
        let (r, _) = played(seed, &mantle_n(n));
        let t = EPOCHS - 1;
        let late: Vec<usize> = (0..r.cols.len()).filter(|&c| r.tube_window_yr[c] > 0.0).collect();
        println!("[mantle:late] seed {seed} N={n}: {} columns hold lava laid in the present's window (flow unit {} m)", late.len(), r.set.tubes.flow_unit_m);
        for &c in &late {
            let (window, lava) = (r.tube_window_yr[c], r.tube_lava_m[c]);
            let resurf = r.resurfacing_yr(c);
            let path = r.iso_path_cut(c, t, None);
            let years: f64 = path.years.iter().sum();
            let (e_mean, e_end) = (path.total_m / years, *path.e_win_m_yr.last().unwrap());
            let soil_m = denude::soil_after_m(0.0, e_end, resurf);
            let rocks = r.ground_rocks(c, t);
            println!(
                "[mantle:late]   column {c} (land {}): lava {lava:.1} m over {:.2e} yr = {:.2} mm/yr, resurfacing {resurf:.0} yr (half the window: {:.0}), E mean {:.1} / end {:.1} m/Myr, steady soil {:.2} m, soil in the resurfacing time {soil_m:.3} m, first layer {:?}, spring {}",
                r.height[t + 1][r.cols[c].cell] > 0,
                window,
                1000.0 * lava / window,
                0.5 * window,
                e_mean * 1.0e6,
                e_end * 1.0e6,
                denude::steady_soil_m(e_end),
                rocks.first().map(|x| x.lith),
                r.water[t][c].spring
            );
        }
    }
}

#[test]
#[ignore = "N=8 seed 22 to the end of epoch 11 (UPTO, default 11): the mantle-on passes of the arid epochs 8-11 at the realm's Newton cap (150) and at a larger one (CAP, default 1000), six storms; writes target/planet-cache/mantle-n8-retry.txt"]
fn n8_seed_22_the_arid_mantle_passes_at_the_newton_cap_and_past_it() {
    let _g = heavy();
    let upto = std::env::var("UPTO").ok().and_then(|v| v.parse::<usize>().ok()).unwrap_or(11);
    let cap = std::env::var("CAP").ok().and_then(|v| v.parse::<usize>().ok()).unwrap_or(1000);
    let mut variants = Vec::new();
    for v in mantle_variants().into_iter().filter(|v| v.mantle) {
        variants.push(Variant { from: 8, ..v.clone() });
        variants.push(Variant { name: format!("{} cap{cap}", v.name), max_newton: Some(cap), from: 8, ..v });
    }
    shadow_install(variants);
    let mut r = Realm::new(world_of(22), &set_n(8)).expect("the realm");
    for _ in 0..=upto {
        let row = r.step().expect("an epoch");
        r.rows.push(row);
    }
    let sh = shadow_take();
    let mut out = String::new();
    for (vi, v) in sh.variants.iter().enumerate() {
        for (k, b) in sh.rows[vi].iter().enumerate() {
            let t = k + v.from;
            out.push_str(&format!(
                "[mantle:retry] {:<24} t{t:2} {:5} converged {:5} {:3} Newton rounds, scaled residual {:.2e} m, imbalance {:.2e}, {:6.1} s | springs {:4.1} % BFI {:.2} depth mean {:6.1} p50 {:5.1} p90 {:6.1} m\n",
                v.name,
                r.rows[t].sky,
                b.converged,
                b.outer,
                b.resid_m,
                b.imbalance,
                b.secs,
                100.0 * f64::from(b.springs) / f64::from(b.land.max(1)),
                b.bfi,
                b.depth_mean,
                b.p50,
                b.p90
            ));
        }
    }
    print!("{out}");
    let _ = std::fs::write(std::env::var("OUT").unwrap_or_else(|_| "target/planet-cache/mantle-n8-retry.txt".to_string()), &out);
}

// ---------------------------------------------------------------------------
// THE SHADOW OF ONE WATER (the lead's order of 11-27 20:45, call 3): the erosion law's off / on plays cannot be compared after epoch 8 (one arid epoch moves the
// coast and every later epoch is another world). So ONE play of the history with ONE WATER off (the reference), and at every epoch, on that epoch's own columns,
// ground and sky and with NO feedback, the lowering each land column would get under
//   [A] the law as it runs (`Realm::iso_path_cut`: the sky's one runoff number);
//   [B] ONE WATER with the water as first built (mantle off, the exponential of 5 mm/h);
//   [C] ONE WATER with the picked water (mantle on, `Storm::earth_by_sky`);
//   [D] [C]'s water with the relief law's reference runoff at 0.7 m/yr in place of 0.25 (`denude::Settings::runoff_ref_m_yr`).
// The water of [B] and [C] is `Realm::start_water_with` (the very start pass ONE WATER runs), the erosion is the law's own function (`iso_path_one_water_with`, which
// `iso_path_one_water` calls), not a copy. `Realm::water_start` calls `erosion_shadow_hook` first thing (a `#[cfg(test)]` line), before the flag's early return, so
// the hook runs at the very point a real ONE WATER play makes its start pass.
// ---------------------------------------------------------------------------

/// The rock classes of the top bed (the bed the realm's water reads, the weathered mantle left out): `Lith`'s, with the debris split by its grain (coarse, mixed, fine)
/// whatever its age.
const EROSION_CLASSES: [&str; 8] = ["crystalline", "lava", "sed-coarse", "sed-mixed", "sed-fine", "carbonate", "evaporite", "other"];

fn erosion_class(l: Option<Lith>) -> usize {
    match l {
        Some(Lith::Crystalline) => 0,
        Some(Lith::Basalt) => 1,
        Some(Lith::UnconsolidatedCoarse) | Some(Lith::SiliciclasticCoarse) => 2,
        Some(Lith::Unconsolidated) | Some(Lith::Siliciclastic) => 3,
        Some(Lith::UnconsolidatedFine) | Some(Lith::SiliciclasticFine) => 4,
        Some(Lith::Carbonate) => 5,
        Some(Lith::Evaporite) => 6,
        _ => 7,
    }
}

const ARM_TEXT: [&str; 4] = ["A the law as it runs (the sky's one runoff number)", "B ONE WATER, water as first built (mantle off, exponential 5 mm/h)", "C ONE WATER, picked water (mantle on, Weibull 0.6 at 1.43 humid / mild, 2.12 arid)", "D = C with the relief law's reference runoff 0.7 m/yr (not 0.25)"];

/// The reference runoff of [D]: the world rivers' mean runoff 0.7 m/yr (Syvitski & Milliman 2007 Table 3, p. 8), the low branch of Montgomery & Brandon's law
/// (relief-law-climate.md items 3 and 4); the Olympic branch they fitted in detail is 1.9 to 3.5 m/yr. A reading, not a source of the law's own number.
const D_REF_RUNOFF_M_YR: f64 = 0.7;

/// The laws of the two waters: [B] the realm's ground water as first built (the mantle off, the one exponential storm of 5 mm/h), [C] the picked water.
fn shadow_waters(base: &ground::Set) -> (ground::Set, ground::Set) {
    let mut b = base.clone();
    b.mantle = false;
    b.storm = ground::Storm::default();
    b.storm_by_sky = None;
    let mut c = base.clone();
    c.mantle = true;
    c.storm_by_sky = Some(ground::Storm::earth_by_sky());
    (b, c)
}

/// What the land step's row says of the paths its jobs hold (`Realm::step`: the same sums in the same order over the land columns, then the mean).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct PathRows {
    cols: u32,
    relief_mean: f64,
    relief_end_mean: f64,
    e_start_mean: f64,
    e_end_mean: f64,
    windows_mean: f64,
    denudation_mean: f64,
    wanted_m: f64,
}

impl PathRows {
    fn add(&mut self, relief_m: f64, p: &IsoPath) {
        self.cols += 1;
        self.relief_mean += relief_m;
        self.relief_end_mean += p.relief_m.last().copied().unwrap_or(0.0);
        self.e_start_mean += p.e_m_yr[0] * 1.0e6;
        self.e_end_mean += p.e_m_yr.last().copied().unwrap_or(0.0) * 1.0e6;
        self.windows_mean += p.ends.len() as f64;
        self.denudation_mean += (p.total_m / p.years.iter().sum::<f64>().max(1.0)) * 1.0e6;
        self.wanted_m += p.total_m;
    }

    fn mean(mut self) -> PathRows {
        if self.cols > 0 {
            let n = f64::from(self.cols);
            self.relief_mean /= n;
            self.relief_end_mean /= n;
            self.e_start_mean /= n;
            self.e_end_mean /= n;
            self.windows_mean /= n;
            self.denudation_mean /= n;
        }
        self
    }
}

/// One land column of an epoch under the four arms.
#[derive(Clone, Debug)]
struct ErosionCol {
    c: usize,
    class: usize,
    relief_m: f64,
    /// The epoch's whole strip, m (`IsoPath::total_m`), per arm A B C D.
    total_m: [f64; 4],
    /// The factor of the relief term, (q / R_ref)^m, per arm; A's is the sky's.
    factor: [f64; 4],
    /// The column's stream water over the net water, [B, C] ([D] reads [C]'s).
    q_net: [f64; 2],
    /// The column's top bed is carbonate: W4's dissolution rate E_sol, m/yr.
    e_sol_m_yr: Option<f64>,
}

#[derive(Clone, Copy, Debug)]
struct ErosionPass {
    converged: bool,
    rescued: bool,
    hash: u64,
    outer: usize,
    resid_m: f64,
    imbalance: f64,
    secs: f64,
}

struct ErosionEpoch {
    t: usize,
    sky: usize,
    net: f64,
    years: f64,
    rows: [PathRows; 4],
    cols: Vec<ErosionCol>,
    pass_b: ErosionPass,
    pass_c: ErosionPass,
}

thread_local! {
    static EROSION: RefCell<Option<Vec<ErosionEpoch>>> = const { RefCell::new(None) };
}

fn erosion_install() {
    EROSION.with(|s| *s.borrow_mut() = Some(Vec::new()));
}

fn erosion_take() -> Vec<ErosionEpoch> {
    EROSION.with(|s| s.borrow_mut().take()).expect("the erosion shadow was installed")
}

/// Write a pass's record for the solver's own tests (`SHADOW_DUMP` names the directory; only the passes that did not converge unless `SHADOW_DUMP_ALL` is set).
fn dump_pass(tag: &str, p: &Pass) {
    let Ok(dir) = std::env::var("SHADOW_DUMP") else { return };
    if p.sol.converged && std::env::var("SHADOW_DUMP_ALL").is_err() {
        return;
    }
    let f = |a: &[f64]| a.iter().map(|x| format!("{x:e}")).collect::<Vec<_>>().join(" ");
    let mut o = String::new();
    o.push_str(&format!("delta {:e}\nz {}\n", p.delta, f(&p.z)));
    o.push_str(&format!("block {}\n", p.block.iter().map(|x| format!("{x}")).collect::<Vec<_>>().join(" ")));
    let rech: Vec<f64> = (0..N).map(|cell| if p.z[cell] > 0.0 { p.net * (1.0 - p.shed[p.block[cell] as usize]) } else { 0.0 }).collect();
    o.push_str(&format!("rech {}\n", f(&rech)));
    for pr in &p.profs {
        let (d, i, j, w) = pr.tables();
        o.push_str(&format!("profile {}|{}|{}|{}\n", f(d), f(i), f(j), f(w)));
    }
    let _ = std::fs::write(format!("{dir}/{tag}{}.txt", if p.sol.converged { "-ok" } else { "-fail" }), o);
}

/// A hash of a pass's table (the bits of every land cell's head), to compare plays of one pass.
fn head_hash(p: &Pass) -> u64 {
    p.sol.head_m.iter().fold(0xcbf2_9ce4_8422_2325u64, |h, x| (h ^ x.to_bits()).wrapping_mul(0x0100_0000_01b3))
}

fn erosion_pass_info(p: &Pass, secs: f64) -> ErosionPass {
    ErosionPass { converged: p.sol.converged, rescued: p.sol.rescued, outer: p.sol.outer, resid_m: p.sol.resid_m, imbalance: p.sol.imbalance(), secs, hash: head_hash(p) }
}

/// The hook `Realm::water_start` calls at the start of every epoch (see the block's head).
pub(super) fn erosion_shadow_hook(r: &Realm, t: usize, annual_k: f64, p_air_atm: f64) {
    EROSION.with(|cell| {
        let mut guard = cell.borrow_mut();
        let Some(rec) = guard.as_mut() else { return };
        assert!(!r.set.river.on, "the shadow reads the epoch's path without the rivers' extra: the rivers are off");
        let n_cols = r.cols.len();
        let height = &r.height[t];
        let (set_b, set_c) = shadow_waters(&r.set.ground);
        let clock = Instant::now();
        let (sw_b, pass_b) = r.start_water_with(&set_b, t, annual_k, p_air_atm);
        let info_b = erosion_pass_info(&pass_b, clock.elapsed().as_secs_f64());
        dump_pass(&format!("start-B-t{t}"), &pass_b);
        let clock = Instant::now();
        let (sw_c, pass_c) = r.start_water_with(&set_c, t, annual_k, p_air_atm);
        let info_c = erosion_pass_info(&pass_c, clock.elapsed().as_secs_f64());
        dump_pass(&format!("start-C-t{t}"), &pass_c);
        let net = pass_b.net;
        let d = r.set.denude;
        let d7 = denude::Settings { runoff_ref_m_yr: D_REF_RUNOFF_M_YR, ..d };
        let years = r.set.epoch_years;
        let mut rows = [PathRows::default(); 4];
        let mut cols = Vec::new();
        for c in 0..n_cols {
            if height[r.cols[c].cell] <= 0 {
                continue;
            }
            // (as `land_job` cuts it: the window the held lava is laid at)
            let cut = r.late_cut(c).filter(|_| !r.late_beds[c].is_empty());
            let pa = r.iso_path_cut(c, t, cut);
            let pb = r.iso_path_one_water_with(&d, c, t, cut, &sw_b);
            let pc = r.iso_path_one_water_with(&d, c, t, cut, &sw_c);
            let pd = r.iso_path_one_water_with(&d7, c, t, cut, &sw_c);
            let relief = f64::from(r.relief[t][c]);
            for (k, p) in [&pa, &pb, &pc, &pd].into_iter().enumerate() {
                rows[k].add(relief, p);
            }
            let top = r.ground_rocks_with(&set_b, c, t).first().map(|x| x.lith);
            cols.push(ErosionCol {
                c,
                class: erosion_class(top),
                relief_m: relief,
                total_m: [pa.total_m, pb.total_m, pc.total_m, pd.total_m],
                factor: [denude::runoff_factor(&d, net), denude::runoff_factor(&d, sw_b.q_col[c]), denude::runoff_factor(&d, sw_c.q_col[c]), denude::runoff_factor(&d7, sw_c.q_col[c])],
                q_net: [sw_b.q_col[c] / net.max(1.0e-300), sw_c.q_col[c] / net.max(1.0e-300)],
                e_sol_m_yr: sw_c.e_sol[c],
            });
        }
        let rows = rows.map(PathRows::mean);
        rec.push(ErosionEpoch { t, sky: r.sky_index(t), net, years, rows, cols, pass_b: info_b, pass_c: info_c });
    });
}

fn pct(sorted: &[f64], q: f64) -> f64 {
    if sorted.is_empty() { f64::NAN } else { ground::quantile(sorted, q) }
}

/// The shadow's tables (the text of target/planet-cache/onewater-shadow-n8.txt).
fn erosion_report(n: i32, secs: f64, real: &Realm, es: &[ErosionEpoch], sh: &Shadow, vc: usize) -> String {
    let mut out = String::new();
    let mut line = |t: String| {
        out.push_str(&t);
        out.push('\n');
    };
    let col_km2 = real.set.column_km2;
    let sky_name = ["humid", "arid", "mild"];
    line(format!("[shadow:n{n}] THE SHADOW OF ONE WATER: seed 22 N={n}: ONE play of the history, ground water on, ONE WATER off, mantle off, rivers off (the reference), {secs:.0} s wall; at the START of every epoch (the point a real ONE WATER play makes its start pass), on that epoch's own columns, ground and sky and with NO feedback, the strip of every land column under"));
    for k in 0..4 {
        line(format!("[shadow:n{n}]   {}", ARM_TEXT[k]));
    }
    line(format!("[shadow:n{n}] erosion = `Realm::iso_path_cut` for [A], `Realm::iso_path_one_water_with` (the function `iso_path_one_water` calls) for [B], [C], [D]; water = `Realm::start_water_with` (the start pass ONE WATER runs). The strip is `IsoPath::total_m`, the whole epoch's, in metres of rock, relief decay included; mean E = strip / the epoch's {:.0} Myr. One column = {col_km2} km2, so a sum of strips x {col_km2} / 1000 is km3.", real.set.epoch_years * 1.0e-6));
    line(format!("[shadow:n{n}] classes: the top bed's rock before any mantle: crystalline, lava, sedimentary by its grain (coarse / mixed / fine, any age), carbonate, evaporite, other. [D]'s mantle is [C]'s (the mantle's soil rule reads the old law's E in the start pass, as a real play does: no feedback)."));
    // the check of the method: [A] against the play's own rows
    let mut worst = 0.0f64;
    for e in es {
        let (a, row) = (&e.rows[0], &real.rows[e.t]);
        assert_eq!(a.cols, row.weathered_cols, "epoch {}: the land columns of the shadow and the land step", e.t);
        assert_eq!(a.wanted_m.to_bits(), row.wanted_m.to_bits(), "epoch {}: [A]'s strip is not the play's `wanted_m`", e.t);
        assert_eq!(a.denudation_mean.to_bits(), row.denudation_mean_m_myr.to_bits(), "epoch {}: [A]'s mean E", e.t);
        assert_eq!(a.e_start_mean.to_bits(), row.e_start_mean_m_myr.to_bits(), "epoch {}: [A]'s E at the start", e.t);
        assert_eq!(a.e_end_mean.to_bits(), row.e_end_mean_m_myr.to_bits(), "epoch {}: [A]'s E at the end", e.t);
        assert_eq!(a.windows_mean.to_bits(), row.windows_mean.to_bits(), "epoch {}: [A]'s windows", e.t);
        assert_eq!(a.relief_mean.to_bits(), row.relief_mean_m.to_bits(), "epoch {}: the relief at the start", e.t);
        assert_eq!(a.relief_end_mean.to_bits(), row.relief_end_mean_m.to_bits(), "epoch {}: the relief at the end", e.t);
        worst = worst.max((a.wanted_m / row.wanted_m.max(1.0e-300) - 1.0).abs());
    }
    line(format!("[shadow:n{n}] METHOD CHECK 1: [A] in the shadow is the play's own land step to the bit, every epoch ({} of them): the land columns, the epoch's strip (`wanted_m`), the mean E, E at the start and at the end, the windows, the relief at the start and at the end (asserted, bit for bit; worst relative difference of the strip {worst:.1e})", es.len()));
    // the passes
    line(format!("[shadow:n{n}] ===== THE PASSES: Newton rounds, scaled residual, imbalance, seconds, converged ====="));
    let (mut open, mut total) = (0u32, 0u32);
    for e in es {
        let c_end = &sh.rows[vc][e.t];
        let f = |p: &ErosionPass| format!("{:3} rounds resid {:.1e} m imbalance {:+.1e} {:5.1} s conv {}{} #{:08x}", p.outer, p.resid_m, p.imbalance, p.secs, p.converged, if p.rescued { " RESCUED" } else { "" }, p.hash >> 32);
        line(format!("[shadow:n{n}] e{:2} {:5} start B: {} | start C: {} | end C: {:3} rounds resid {:.1e} m imbalance {:+.1e} {:5.1} s conv {}{} #{:08x}", e.t, sky_name[e.sky], f(&e.pass_b), f(&e.pass_c), c_end.outer, c_end.resid_m, c_end.imbalance, c_end.secs, c_end.converged, if c_end.rescued { " RESCUED" } else { "" }, c_end.hash >> 32));
        for ok in [e.pass_b.converged, e.pass_c.converged, c_end.converged] {
            total += 1;
            open += u32::from(!ok);
        }
    }
    line(format!("[shadow:n{n}] passes that did NOT close (start B, start C, end C over {} epochs): {open} of {total}", es.len()));
    // per epoch
    let mut hist = [[0.0f64; 4]; 8];
    let mut hist_sky = [[0.0f64; 4]; 3];
    let mut hist_cols = [0u64; 8];
    let mut per_epoch: Vec<(usize, usize, [f64; 4], u32)> = Vec::new();
    for e in es {
        line(format!("[shadow:n{n}] ===== EPOCH {} ({} sky, net water {:.3} m/yr, {} land columns; relief mean {:.0} m; E mean A {:.1} B {:.1} C {:.1} D {:.1} m/Myr) =====", e.t, sky_name[e.sky], e.net, e.cols.len(), e.rows[0].relief_mean, e.rows[0].denudation_mean, e.rows[1].denudation_mean, e.rows[2].denudation_mean, e.rows[3].denudation_mean));
        line(format!("[shadow:n{n}] e{:2} {:<12} {:>5} {:>7} {:>7} | {:>7} {:>7} {:>7} {:>7} | {:>9} {:>9} {:>9} {:>9} | {:>6} {:>6} {:>6} | factor {:>5} {:>5} {:>5} {:>5} | relief m", e.t, "class", "cols", "qs/net B", "qs/net C", "E A", "E B", "E C", "E D", "strip A", "strip B", "strip C", "strip D", "B/A", "C/A", "D/A", "A", "B", "C", "D"));
        let mut all = [0.0f64; 4];
        for k in 0..=8usize {
            let sel: Vec<&ErosionCol> = e.cols.iter().filter(|x| k == 8 || x.class == k).collect();
            if sel.is_empty() {
                continue;
            }
            let n_c = sel.len() as f64;
            let sum = |f: &dyn Fn(&ErosionCol) -> f64| sel.iter().map(|x| f(x)).sum::<f64>();
            let strip: [f64; 4] = std::array::from_fn(|a| sum(&|x| x.total_m[a]));
            let eyrs = e.years;
            let name = if k == 8 { "ALL LAND" } else { EROSION_CLASSES[k] };
            let ratio = |a: usize| if strip[0] > 0.0 { strip[a] / strip[0] } else { f64::NAN };
            line(format!(
                "[shadow:n{n}] e{:2} {:<12} {:5} {:8.3} {:8.3} | {:7.1} {:7.1} {:7.1} {:7.1} | {:9.1} {:9.1} {:9.1} {:9.1} | {:6.3} {:6.3} {:6.3} | factor {:5.2} {:5.2} {:5.2} {:5.2} | {:6.0}",
                e.t,
                name,
                sel.len(),
                sum(&|x| x.q_net[0]) / n_c,
                sum(&|x| x.q_net[1]) / n_c,
                strip[0] / n_c / eyrs * 1.0e6,
                strip[1] / n_c / eyrs * 1.0e6,
                strip[2] / n_c / eyrs * 1.0e6,
                strip[3] / n_c / eyrs * 1.0e6,
                strip[0],
                strip[1],
                strip[2],
                strip[3],
                ratio(1),
                ratio(2),
                ratio(3),
                sum(&|x| x.factor[0]) / n_c,
                sum(&|x| x.factor[1]) / n_c,
                sum(&|x| x.factor[2]) / n_c,
                sum(&|x| x.factor[3]) / n_c,
                sum(&|x| x.relief_m) / n_c
            ));
            if k == 8 {
                all = strip;
            } else {
                for a in 0..4 {
                    hist[k][a] += strip[a];
                }
                hist_cols[k] += sel.len() as u64;
            }
        }
        for a in 0..4 {
            hist_sky[e.sky][a] += all[a];
        }
        // the 10 / 50 / 90 % points of the ratios over the columns whose A strip is positive
        for (a, name) in [(2usize, "C/A"), (1, "B/A"), (3, "D/A")] {
            let mut rs: Vec<f64> = e.cols.iter().filter(|x| x.total_m[0] > 0.0).map(|x| x.total_m[a] / x.total_m[0]).collect();
            rs.sort_by(|x, y| x.partial_cmp(y).unwrap());
            line(format!("[shadow:n{n}] e{:2} {name} over the {} columns: 10 % {:.3}  50 % {:.3}  90 % {:.3}", e.t, rs.len(), pct(&rs, 0.1), pct(&rs, 0.5), pct(&rs, 0.9)));
        }
        // dry cliffs: over 1000 m of relief, the factor under 0.1
        for (a, name) in [(1usize, "B"), (2, "C"), (3, "D")] {
            let cliffs: Vec<&ErosionCol> = e.cols.iter().filter(|x| x.relief_m > 1000.0 && x.factor[a] < 0.1).collect();
            let mut by = [0u32; 8];
            cliffs.iter().for_each(|x| by[x.class] += 1);
            let listed: Vec<String> = (0..8).filter(|&k| by[k] > 0).map(|k| format!("{} {}", by[k], EROSION_CLASSES[k])).collect();
            let (sa, sx) = (cliffs.iter().map(|x| x.total_m[0]).sum::<f64>(), cliffs.iter().map(|x| x.total_m[a]).sum::<f64>());
            line(format!("[shadow:n{n}] e{:2} dry cliffs under {name} (relief over 1000 m, factor under 0.1): {}{}{}", e.t, cliffs.len(), if listed.is_empty() { String::new() } else { format!(" ({})", listed.join(", ")) }, if cliffs.is_empty() { String::new() } else { format!("; their strip A {sa:.0} -> {name} {sx:.0} m (the epoch's all-land difference {:+.0} m)", e.cols.iter().map(|x| x.total_m[a] - x.total_m[0]).sum::<f64>()) }));
        }
        // carbonate tops: E under A, B, C against the dissolution
        let carb: Vec<&ErosionCol> = e.cols.iter().filter(|x| x.class == 5).collect();
        if !carb.is_empty() {
            let m = |a: usize| carb.iter().map(|x| x.total_m[a]).sum::<f64>() / carb.len() as f64 / e.years * 1.0e6;
            let es_m = carb.iter().filter_map(|x| x.e_sol_m_yr).sum::<f64>() / carb.iter().filter(|x| x.e_sol_m_yr.is_some()).count().max(1) as f64 * 1.0e6;
            line(format!("[shadow:n{n}] e{:2} carbonate-TOP columns {}: E under A {:.1}, B {:.1}, C {:.1}, D {:.1} m/Myr against their dissolution rate E_sol {:.2} m/Myr (A / E_sol = {:.1})", e.t, carb.len(), m(0), m(1), m(2), m(3), es_m, m(0) / es_m));
        }
        per_epoch.push((e.t, e.sky, all, e.cols.len() as u32));
    }
    // the whole history
    line(format!("[shadow:n{n}] ===== THE WHOLE HISTORY: the summed strip of the land columns over the {} epochs, m x columns (x {col_km2} / 1000 = km3) =====", es.len()));
    line(format!("[shadow:n{n}] {:<14} {:>11} {:>13} {:>13} {:>13} {:>13} | {:>7} {:>7} {:>7}", "class", "column-epochs", "A", "B", "C", "D", "B/A", "C/A", "D/A"));
    let mut tot = [0.0f64; 4];
    let mut tot_cols = 0u64;
    for k in 0..8usize {
        let s = hist[k];
        if hist_cols[k] == 0 {
            continue;
        }
        for a in 0..4 {
            tot[a] += s[a];
        }
        tot_cols += hist_cols[k];
        line(format!("[shadow:n{n}] {:<14} {:>11} {:13.4e} {:13.4e} {:13.4e} {:13.4e} | {:7.3} {:7.3} {:7.3}", EROSION_CLASSES[k], hist_cols[k], s[0], s[1], s[2], s[3], s[1] / s[0], s[2] / s[0], s[3] / s[0]));
    }
    line(format!("[shadow:n{n}] {:<14} {:>11} {:13.4e} {:13.4e} {:13.4e} {:13.4e} | {:7.3} {:7.3} {:7.3}", "ALL", tot_cols, tot[0], tot[1], tot[2], tot[3], tot[1] / tot[0], tot[2] / tot[0], tot[3] / tot[0]));
    line(format!("[shadow:n{n}] in km3 of rock over the whole history: A {:.4e}  B {:.4e}  C {:.4e}  D {:.4e}", tot[0] * col_km2 / 1000.0, tot[1] * col_km2 / 1000.0, tot[2] * col_km2 / 1000.0, tot[3] * col_km2 / 1000.0));
    line(format!("[shadow:n{n}] by the sky (the strip summed over the epochs of each sky):"));
    for sky in 0..3 {
        let s = hist_sky[sky];
        let ne = es.iter().filter(|e| e.sky == sky).count();
        if ne > 0 {
            line(format!("[shadow:n{n}]   {:<6} {:2} epochs: A {:12.4e} B {:12.4e} C {:12.4e} D {:12.4e} | B/A {:.3} C/A {:.3} D/A {:.3}", sky_name[sky], ne, s[0], s[1], s[2], s[3], s[1] / s[0], s[2] / s[0], s[3] / s[0]));
        }
    }
    line(format!("[shadow:n{n}] by epoch (all land): {:>3} {:>5} {:>5} {:>13} {:>13} {:>13} {:>13} | {:>6} {:>6} {:>6}", "t", "sky", "cols", "A", "B", "C", "D", "B/A", "C/A", "D/A"));
    for (t, sky, s, nc) in &per_epoch {
        line(format!("[shadow:n{n}]   e{t:2} {:>5} {nc:5} {:13.4e} {:13.4e} {:13.4e} {:13.4e} | {:6.3} {:6.3} {:6.3}", sky_name[*sky], s[0], s[1], s[2], s[3], s[1] / s[0], s[2] / s[0], s[3] / s[0]));
    }
    // where C differs most from A: the epoch x class cells with the largest strip difference
    let mut cells: Vec<(f64, usize, usize, f64, f64, f64)> = Vec::new();
    for e in es {
        for k in 0..8usize {
            let sel: Vec<&ErosionCol> = e.cols.iter().filter(|x| x.class == k).collect();
            if sel.is_empty() {
                continue;
            }
            let (a, c) = (sel.iter().map(|x| x.total_m[0]).sum::<f64>(), sel.iter().map(|x| x.total_m[2]).sum::<f64>());
            cells.push((c - a, e.t, k, a, c, sel.iter().map(|x| x.q_net[1]).sum::<f64>() / sel.len() as f64));
        }
    }
    cells.sort_by(|x, y| y.0.abs().partial_cmp(&x.0.abs()).unwrap());
    line(format!("[shadow:n{n}] the epoch x class cells where C's strip differs most from A's (largest |C - A| in m x columns):"));
    for (d, t, k, a, c, q) in cells.iter().take(12) {
        line(format!("[shadow:n{n}]   e{t:2} {:5} {:<12} A {a:10.1} C {c:10.1} (C - A {d:+10.1}, C/A {:.3}; q_s/net under C {q:.3})", sky_name[es[*t].sky], EROSION_CLASSES[*k], c / a));
    }
    line(format!("[shadow:n{n}] FIRST-ORDER LEDGER: rock only. The CO2 the land consumes scales with what is stripped only where the soil is supply-limited, so NO CO2 is estimated here."));
    out
}

#[test]
#[ignore = "THE SHADOW OF ONE WATER: seed 22 at N (default 8): ONE play (ground water on, ONE WATER off) and at every epoch the strip of every land column under A (the law as it runs), B (ONE WATER, first-built water), C (picked water), D (C with the relief law's reference runoff 0.7); writes target/planet-cache/onewater-shadow-n<N>.txt (SHADOW_DUMP=<dir> keeps the passes that do not close)"]
fn n8_seed_22_the_shadow_of_one_water() {
    let _g = heavy();
    let n = std::env::var("N").ok().and_then(|v| v.parse::<i32>().ok()).unwrap_or(8);
    // the end pass of [C] (mantle on, the storm by sky) as the existing machinery runs it on the same ground
    let mut vc = Variant::new("C-end".into(), true, ground::Storm::default());
    vc.by_sky = Some(ground::Storm::earth_by_sky());
    shadow_install(vec![vc]);
    erosion_install();
    // (the rivers off, by hand: this is the erosion without them, the reference the text above names; `erosion_shadow_hook` asserts it)
    let mut set = set_n(n);
    set.river.on = false;
    let (real, secs) = played(22, &set);
    let es = erosion_take();
    let sh = shadow_take();
    assert_eq!(es.len(), EPOCHS, "one shadow an epoch");
    let out = erosion_report(n, secs, &real, &es, &sh, 0);
    print!("{out}");
    let _ = std::fs::write(format!("target/planet-cache/onewater-shadow-n{n}.txt"), &out);
    // every land column of every epoch, for the analysis the tables cannot hold
    let mut csv = String::from("t,sky,col,class,relief_m,strip_A_m,strip_B_m,strip_C_m,strip_D_m,qs_net_B,qs_net_C,factor_A,factor_B,factor_C,factor_D,e_sol_m_myr\n");
    for e in &es {
        for x in &e.cols {
            csv.push_str(&format!(
                "{},{},{},{},{:.1},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.5},{:.5},{:.5},{:.5},{}\n",
                e.t,
                ["humid", "arid", "mild"][e.sky],
                x.c,
                EROSION_CLASSES[x.class],
                x.relief_m,
                x.total_m[0],
                x.total_m[1],
                x.total_m[2],
                x.total_m[3],
                x.q_net[0],
                x.q_net[1],
                x.factor[0],
                x.factor[1],
                x.factor[2],
                x.factor[3],
                x.e_sol_m_yr.map_or(String::from(""), |v| format!("{:.4}", v * 1.0e6))
            ));
        }
    }
    let _ = std::fs::write(format!("target/planet-cache/onewater-shadow-n{n}-columns.csv"), csv);
}

/// Play seed 22 at N=32 with the shadow installed, flipping the flags of the REAL realm for the single steps `checks` name ((epoch, which): 'B' = ONE WATER on
/// with the water as first built, 'C' = ONE WATER on with the mantle and the storm by sky), and give back the realm's rows of those steps with the shadow's arms
/// of the same steps: a shadow of a state must be what a real ONE WATER step from that state is. (The realm is the one object; a flipped step moves it to another
/// history, and every later check is again of the state it stands in.)
fn flipped_plays(n: i32, checks: &[(usize, char)]) -> Vec<(usize, char, EpochRow, ErosionEpoch)> {
    erosion_install();
    // (11-28: the water is the default, so the realm's own state between the flipped steps is put by hand as it was: the ground water on, ONE WATER, the mantle and the storm
    // by sky off. Each flipped step then states its own: B has the mantle off and the one storm (the water as first built), C the mantle on and Earth's storm by sky, so a
    // shadow arm and the real step are the same settings)
    let mut base = set_n(n);
    base.one_water = false;
    base.ground.mantle = false;
    base.ground.storm_by_sky = None;
    // (the rivers off, by hand: the shadow is a test of the erosion without them. It reads the epoch's path with no rivers' extra (`erosion_shadow_hook` asserts the rivers are off), and a
    // real step it is compared with must be a step of the same law; with the rivers on the default's play would add the slots' rock to the real step's strip and not to the shadow's)
    base.river.on = false;
    let mut r = Realm::new(world_of(22), &base).expect("the realm");
    let mut real_rows: Vec<(usize, char, EpochRow)> = Vec::new();
    let last = checks.iter().map(|c| c.0).max().unwrap_or(0);
    while r.t_next <= last {
        let t = r.t_next;
        let which = checks.iter().find(|c| c.0 == t).map(|c| c.1);
        if let Some(w) = which {
            r.start_water.truncate(t);
            r.start_water.resize(t, ground_water::StartWater::default());
            r.set.one_water = true;
            r.set.ground.mantle = w == 'C';
            r.set.ground.storm_by_sky = if w == 'C' { Some(ground::Storm::earth_by_sky()) } else { None };
        }
        let row = r.step().expect("an epoch");
        if let Some(w) = which {
            r.set.one_water = false;
            r.set.ground.mantle = false;
            r.set.ground.storm_by_sky = None;
            real_rows.push((t, w, row.clone()));
        }
        r.rows.push(row);
    }
    let es = erosion_take();
    let mut es: Vec<Option<ErosionEpoch>> = es.into_iter().map(Some).collect();
    real_rows.into_iter().map(|(t, w, row)| (t, w, row, es[t].take().expect("the epoch's shadow"))).collect()
}

fn n32_flip_check(n: i32) {
    let checks: Vec<(usize, char)> = vec![(0, 'B'), (2, 'B'), (3, 'C'), (7, 'B'), (8, 'C'), (9, 'B')];
    let mut got = flipped_plays(n, &checks);
    // epoch 0 from the very first state: the same two steps from fresh realms (the first state of both histories)
    for w in ['B', 'C'] {
        got.extend(flipped_plays(n, &[(0, w)]).into_iter());
    }
    let mut seen_arid = false;
    for (t, w, row, es) in &got {
        let arm = if *w == 'B' { 1 } else { 2 };
        let (a, s) = (&es.rows[arm], row);
        assert_eq!(a.cols, s.weathered_cols, "epoch {t} {w}: the land columns");
        assert_eq!(a.wanted_m.to_bits(), s.wanted_m.to_bits(), "epoch {t} {w}: the real ONE WATER step's strip is the shadow's [{w}] strip");
        assert_eq!(a.denudation_mean.to_bits(), s.denudation_mean_m_myr.to_bits(), "epoch {t} {w}: mean E");
        assert_eq!(a.e_start_mean.to_bits(), s.e_start_mean_m_myr.to_bits(), "epoch {t} {w}: E at the start");
        assert_eq!(a.e_end_mean.to_bits(), s.e_end_mean_m_myr.to_bits(), "epoch {t} {w}: E at the end");
        assert_eq!(a.windows_mean.to_bits(), s.windows_mean.to_bits(), "epoch {t} {w}: windows");
        assert_eq!(a.relief_end_mean.to_bits(), s.relief_end_mean_m.to_bits(), "epoch {t} {w}: relief at the end");
        // the real row's own ONE WATER numbers (the class means of q_s / net) are the shadow's columns'
        assert!(s.one_water.on && s.one_water.land_cols as usize == es.cols.len());
        seen_arid |= es.sky == 1;
        // [A] of the same step is the old law on this state (the real step used the one it was flipped to)
        println!("[shadow check] N={n} epoch {t} ({}) [{w}]: real ONE WATER step strip {:.6e} m = shadow {:.6e} (bit for bit); old law on this state {:.6e}; {} land columns", ["humid", "arid", "mild"][es.sky], s.wanted_m, a.wanted_m, es.rows[0].wanted_m, a.cols);
    }
    assert!(seen_arid, "the check includes an arid epoch");
}

#[test]
fn n32_the_erosion_shadow_is_what_a_real_one_water_step_from_the_same_state_gives() {
    let _g = heavy();
    n32_flip_check(32);
}

#[test]
fn the_relief_law_s_own_e_by_relief_sky_and_reference_runoff_printed() {
    // THE LAW ALONE: Montgomery & Brandon's E(R) with its relief term scaled by (q / R_ref)^0.59 (denude.rs), the sky's one runoff number as the water (the old law), at relief 350, 500,
    // 700 and 1000 m under the three skies, for the reference 0.25 m/yr (judgment, no source) and 0.7 (the world rivers' mean runoff, Syvitski & Milliman 2007 Table 3). Printed, never asserted.
    let set = Settings::default();
    let d25 = set.denude;
    let d07 = denude::Settings { runoff_ref_m_yr: D_REF_RUNOFF_M_YR, ..d25 };
    assert_eq!(d25.runoff_ref_m_yr, 0.25, "the realm's default reference is the judgment 0.25");
    let mut out = String::new();
    let mut line = |t: String| {
        out.push_str(&t);
        out.push('\n');
    };
    line(format!("[shadow:law] THE RELIEF LAW'S OWN E (m/Myr), the law as it runs (the sky's one runoff number as the water), exponent {}: E = E0 + factor x K R / (1 - (R/Rc)^2), E0 = 10 m/Myr (not scaled), K = 0.25 m/Myr per m, Rc = 1500 m (Montgomery & Brandon 2002 Eq. 2 and Fig. 4), factor = (q / R_ref)^0.59", d25.runoff_exponent));
    line(format!("[shadow:law] {:<26} {:>8} | {:>9} {:>9} {:>9} {:>9} | factor", "sky (runoff m/yr)", "R_ref", "R=350 m", "R=500 m", "R=700 m", "R=1000 m"));
    let skies = [("humid", set.runoff_m_per_yr[0]), ("arid", set.runoff_m_per_yr[1]), ("mild", set.runoff_m_per_yr[2])];
    let m_and_b: Vec<f64> = [350.0, 500.0, 700.0, 1000.0].iter().map(|&r| denude::denudation_m_yr(denude::ReliefLaw::MontgomeryBrandon, r) * 1.0e6).collect();
    line(format!("[shadow:law] {:<26} {:>8} | {:9.1} {:9.1} {:9.1} {:9.1} | 1 (the law with no climate)", "Montgomery & Brandon as printed", "-", m_and_b[0], m_and_b[1], m_and_b[2], m_and_b[3]));
    for (name, q) in skies {
        for (dn, d) in [(0.25, &d25), (0.7, &d07)] {
            let e: Vec<f64> = [350.0, 500.0, 700.0, 1000.0].iter().map(|&r| denude::denudation_in_climate_m_yr(d, r, q) * 1.0e6).collect();
            line(format!("[shadow:law] {:<26} {:>8} | {:9.1} {:9.1} {:9.1} {:9.1} | {:.3}", format!("{name} ({q})"), dn, e[0], e[1], e[2], e[3], denude::runoff_factor(d, q)));
        }
    }
    line("[shadow:law] against the measurements: Kauai (Ferrier et al. 2013, GSA Bull. 125:1146, abstract): million-year basin rates 8 to 335 t/km2/yr = 3.1 to 129 m/Myr (2.6 g/cm3) over a mean annual rainfall of 0.5 to 9.5 m/yr, 4-5 Myr basalt. The basins' relief is NOT printed in any source read (relief-law-climate.md item 5 and 7): the comparison is by rainfall only. Note the realm's `runoff` is P - E (humid 1.612, mild 0.3, arid 0.05 m/yr), not the rain.".to_string());
    line("[shadow:law] the references: world rivers' mean runoff 0.7 m/yr (Syvitski & Milliman 2007 Table 3, p. 8; 'most world rivers ... Q/A <= 0.4 m/yr'); the Olympic Mountains' gauged runoff 1.9 (Elwha) to 3.5 (Hoh) m/yr (USGS 2001 data reports); Montgomery & Brandon print no runoff (relief-law-climate.md items 1-4).".to_string());
    print!("{out}");
    let _ = std::fs::write("target/planet-cache/onewater-shadow-law.txt", &out);
    // arithmetic only: the factor is 1 at the reference, and the relief term (not E0) is what it scales
    for d in [&d25, &d07] {
        let r = d.runoff_ref_m_yr;
        assert!((denude::runoff_factor(d, r) - 1.0).abs() < 1.0e-12);
        let e = denude::denudation_in_climate_m_yr(d, 700.0, r);
        assert!((e - denude::denudation_m_yr(denude::ReliefLaw::MontgomeryBrandon, 700.0)).abs() < 1.0e-12);
        assert!((denude::denudation_in_climate_m_yr(d, 0.0, 3.0) - denude::denudation_m_yr(denude::ReliefLaw::MontgomeryBrandon, 0.0)).abs() < 1.0e-12);
    }
}

#[test]
fn the_pass_reads_the_epochs_sky_and_no_storm_by_sky_is_the_old_pass_to_the_bit() {
    // N=32, seed 22 to epoch 8 (e0 mild, e1-e5 humid, e6 mild, e7-e11 arid): the ground-water pass of epoch t under `storm_by_sky` is the pass of the one storm the
    // epoch's sky names, to the bit; with `storm_by_sky` None it is the pass of the realm's own laws; and the three skies' storms do move the water
    let _g = heavy();
    // (11-28: the storm by sky is on by default, so the realm of "the realm's own laws, no storm by sky" is built with it put off by hand; the arms below that
    // read the sky's storm name `storm_by_sky: Some(earth)` themselves)
    let mut own = set_n(32);
    own.ground.storm_by_sky = None;
    let mut r = Realm::new(world_of(22), &own).expect("the realm");
    for _ in 0..9 {
        let row = r.step().expect("an epoch");
        r.rows.push(row);
    }
    let earth = ground::Storm::earth_by_sky();
    let bits = |p: &Pass| (p.shed.iter().map(|x| x.to_bits()).collect::<Vec<_>>(), p.sol.head_m.iter().map(|x| x.to_bits()).collect::<Vec<_>>(), p.sol.springs_m3_yr.to_bits());
    let mut skies_seen = [false; 3];
    let mut means = [f64::NAN; 3];
    for t in [1usize, 7, 8, 0] {
        let sky = r.sky_index(t);
        skies_seen[sky] = true;
        let height = r.height[t].clone();
        let base = r.set.ground.clone();
        let old = r.ground_pass_with(&base, t, &height, false, None);
        let none = r.ground_pass_with(&ground::Set { storm_by_sky: None, ..base.clone() }, t, &height, false, None);
        assert_eq!(bits(&old), bits(&none), "epoch {t}: no storm by sky is the old pass");
        let by = ground::Set { storm_by_sky: Some(earth), ..base.clone() };
        let one = ground::Set { storm: earth[sky], ..base.clone() };
        let (pb, p1) = (r.ground_pass_with(&by, t, &height, false, None), r.ground_pass_with(&one, t, &height, false, None));
        assert_eq!(bits(&pb), bits(&p1), "epoch {t} ({}): the pass reads its sky's storm", ["humid", "arid", "mild"][sky]);
        // the other skies' storms are other water: the arid mean 2.12 sheds more than the wet 1.43 over the same ground
        let other = ground::Set { storm: earth[(sky + 1) % 3], ..base.clone() };
        let po = r.ground_pass_with(&other, t, &height, false, None);
        if earth[(sky + 1) % 3] != earth[sky] {
            assert_ne!(pb.shed.iter().map(|x| x.to_bits()).collect::<Vec<_>>(), po.shed.iter().map(|x| x.to_bits()).collect::<Vec<_>>(), "epoch {t}: the sky's storm moves the shed");
        }
        means[sky] = pb.shed.iter().sum::<f64>() / pb.shed.len() as f64;
        // the rivers' split reads the same sky
        r.set.ground.storm_by_sky = Some(earth);
        let c = (0..r.cols.len()).find(|&c| r.height[t][r.cols[c].cell] > 0).expect("a land column");
        let (s, k) = (r.runoff_split(c, t), r.set.ground.surface_k_of(&r.ground_rocks(c, t), r.gravity).unwrap());
        assert_eq!(s.overland_m_yr.to_bits(), (r.runoff_of(c, t) * r.set.ground.runoff_share_in(sky, k)).to_bits());
        r.set.ground.storm_by_sky = None;
    }
    assert!(skies_seen.iter().all(|&x| x), "all three skies were read");
    println!("[storm by sky] N=32 mean shed share over the columns: humid {:.4}, arid {:.4}, mild {:.4}", means[0], means[1], means[2]);
}

// ===========================================================================
// IS THE "SPRINGS EVERYWHERE" MISS THE MAP'S FAULT? (the lead's order of 11-28; a measurement, nothing in the laws or the solver changes)
// ===========================================================================
//
// The same solver (`ground::solve`), the same rock (each column's beds as the realm has them at the present, with the weathered mantle), the same storm, the same
// recharge, on three 1 km ground maps of seed 22 at the epoch the hook is asked for (the present, epoch 23, by default):
//   R  the realm's own ground (its columns' elevations laid bilinearly between the columns' centres, its own coast): what the realm solves;
//   O  the old geology's 1 km map of that epoch (`World::above`): its valleys are resolved (Hack's exponent 0.54 there, `hack_and_the_slope_area_...`);
//   P  the old geology's map taken at the columns' cells only and laid between them the way the realm lays its own (`Realm::datum_map`, sea level 0): the same
//      large-scale ground as O with no relief under the column spacing. P against O differs in the height field's sub-column relief and in nothing else.
// The rock of a map cell is the rock of the column of its block (`Realm::col_of_cell`, the realm's own assignment: the nearest column, no interpolation of the
// rock), the recharge of a land cell (map height over 0) is the net water less its column's shed share, exactly as `Realm::ground_pass_with` makes them.
// The hook runs `ground_pass_with` itself on each map (the realm's own code path). Nothing here is asserted against a benchmark: every number is printed.
//
// Run: cd target/planet-cache/geolab-d && CARGO_TARGET_DIR=target/planet-cache/geolab-target-springs TMPDIR=target/planet-cache cargo test --offline --release --lib -- chem::realm::ground_water::tests::n8_seed_22_springs --ignored --nocapture --test-threads=1
// (SPRINGS_EPOCHS=23 or a comma list, N=8, SPRINGS_DUMP=<dir> keeps the passes' inputs for `springs_replay_the_dumped_passes_with_levers`).

use crate::world::chem::river as rv;

fn lith_code(l: Lith) -> u8 {
    match l {
        Lith::Basalt => 0,
        Lith::Crystalline => 1,
        Lith::UnconsolidatedCoarse => 2,
        Lith::Unconsolidated => 3,
        Lith::UnconsolidatedFine => 4,
        Lith::SiliciclasticCoarse => 5,
        Lith::Siliciclastic => 6,
        Lith::SiliciclasticFine => 7,
        Lith::Carbonate => 8,
        Lith::Evaporite => 9,
        Lith::Saprolite => 10,
        Lith::Fissured => 11,
        Lith::LavaClay => 12,
    }
}

fn lith_of_code(c: u8) -> Lith {
    [Lith::Basalt, Lith::Crystalline, Lith::UnconsolidatedCoarse, Lith::Unconsolidated, Lith::UnconsolidatedFine, Lith::SiliciclasticCoarse, Lith::Siliciclastic, Lith::SiliciclasticFine, Lith::Carbonate, Lith::Evaporite, Lith::Saprolite, Lith::Fissured, Lith::LavaClay][c as usize]
}

struct SpringsRun {
    epochs: Vec<usize>,
    out: String,
}

thread_local! {
    static SPRINGS: RefCell<Option<SpringsRun>> = const { RefCell::new(None) };
}

fn springs_install(epochs: Vec<usize>) {
    SPRINGS.with(|s| *s.borrow_mut() = Some(SpringsRun { epochs, out: String::new() }));
}

fn springs_take() -> String {
    SPRINGS.with(|s| s.borrow_mut().take()).expect("the springs run was installed").out
}

/// The laws the arms run under: the lead's picked ones (the weathered mantle on, the Weibull storm by sky), the storm alone (mantle off), and today's (mantle off, exponential 5 mm/h).
fn springs_laws(base: &ground::Set) -> Vec<(&'static str, ground::Set)> {
    let mut picked = base.clone();
    // (11-28: the springs' laws are the ground water WITHOUT the rule inside the cell, which is now a default; the hillslope scans put it on by hand)
    picked.hillslope = None;
    picked.mantle = true;
    picked.storm_by_sky = Some(ground::Storm::earth_by_sky());
    let mut storm_only = picked.clone();
    storm_only.mantle = false;
    let mut today = base.clone();
    today.hillslope = None;
    today.mantle = false;
    today.storm_by_sky = None;
    vec![("picked", picked), ("storm-only", storm_only), ("today", today)]
}

/// The share (percent) of a sorted list at or under `x`.
fn share_le(sorted: &[f64], x: f64) -> f64 {
    100.0 * sorted.partition_point(|&d| d <= x) as f64 / sorted.len().max(1) as f64
}

/// For every land cell of a map, the distance (km, centres) to the nearest stream cell (a land cell that drains `river_km2` or more) or the coast (a sea cell with a land
/// 4-neighbour), the ground of that drain (a stream cell's own, the coast's 0), and the distance to the nearest stream alone.
struct Near {
    x_km: Vec<f32>,
    z_drain: Vec<f32>,
    xs_km: Vec<f32>,
    /// The distance to the nearest coast cell alone.
    xc_km: Vec<f32>,
    streams: u32,
}

fn springs_near(map: &[i16], area: &[u32], river_km2: u32) -> Near {
    let mut streams: Vec<(f32, f32, f32)> = Vec::new();
    let mut coast: Vec<(f32, f32, f32)> = Vec::new();
    for i in 0..N {
        let (x, y) = ((i as i32 % W) as f32, (i as i32 / W) as f32);
        if map[i] > 0 {
            if area[i] >= river_km2 {
                streams.push((x, y, f32::from(map[i])));
            }
        } else {
            let (xi, yi) = (i as i32 % W, i as i32 / W);
            let land_next = [(1, 0), (-1, 0), (0, 1), (0, -1)].iter().any(|&(dx, dy)| {
                let (nx, ny) = (xi + dx, yi + dy);
                nx >= 0 && ny >= 0 && nx < W && ny < H && map[(ny * W + nx) as usize] > 0
            });
            if land_next {
                coast.push((x, y, 0.0));
            }
        }
    }
    let mut near = Near { x_km: vec![0.0; N], z_drain: vec![0.0; N], xs_km: vec![0.0; N], xc_km: vec![0.0; N], streams: streams.len() as u32 };
    for i in 0..N {
        if map[i] <= 0 {
            continue;
        }
        let (x, y) = ((i as i32 % W) as f32, (i as i32 / W) as f32);
        let (mut best, mut zb, mut best_s) = (f32::INFINITY, 0.0f32, f32::INFINITY);
        for &(sx, sy, sz) in &streams {
            let d2 = (sx - x) * (sx - x) + (sy - y) * (sy - y);
            if d2 < best {
                best = d2;
                zb = sz;
            }
            best_s = best_s.min(d2);
        }
        let mut best_c = f32::INFINITY;
        for &(sx, sy, sz) in &coast {
            let d2 = (sx - x) * (sx - x) + (sy - y) * (sy - y);
            best_c = best_c.min(d2);
            if d2 < best {
                best = d2;
                zb = sz;
            }
        }
        near.xc_km[i] = if best_c.is_finite() { best_c.sqrt() } else { f32::NAN };
        near.x_km[i] = best.sqrt();
        near.z_drain[i] = zb;
        near.xs_km[i] = if best_s.is_finite() { best_s.sqrt() } else { f32::NAN };
    }
    near
}

fn med_f32(v: &mut Vec<f64>) -> f64 {
    v.retain(|x| x.is_finite());
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    ground::quantile(v, 0.5)
}

/// The map's own numbers: land cells, the relief a cell's window holds, the D8 network's Hack fit (as the river test prints it), the streams' density and the median distance of a land
/// cell to its nearest stream or coast and to its nearest stream alone.
fn springs_map_lines(tag: &str, map: &[i16], set: &Settings, net: f64) -> (Vec<String>, Near) {
    let d = drain_map(map, net, set);
    let near = springs_near(map, &d.area, set.river_km2);
    let land: Vec<usize> = (0..N).filter(|&i| map[i] > 0).collect();
    let skip: Vec<bool> = map.iter().map(|&a| a <= 0).collect();
    let sn = rv::Net { w: W as usize, h: H as usize, height: map, down: &d.down, area_km2: &d.area, skip: &skip };
    let ord = sn.downstream_order();
    let main = rv::main_stream_km(&sn, &ord);
    let hack = rv::hack_fit(&sn, &ord, &main, 25);
    let mut relief: Vec<f64> = land.iter().map(|&i| relief_in(map, i, set.relief_radius_km)).collect();
    relief.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut x: Vec<f64> = land.iter().map(|&i| f64::from(near.x_km[i])).collect();
    x.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut xs: Vec<f64> = land.iter().map(|&i| f64::from(near.xs_km[i])).filter(|v| v.is_finite()).collect();
    xs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mean_x = x.iter().sum::<f64>() / x.len().max(1) as f64;
    let mut lines = Vec::new();
    lines.push(format!(
        "[springs:{tag}] the map: land {} cells ({:.1} % of the map), median relief in {:.0} km {:.0} m (quartiles {:.0} / {:.0}), highest {} m | stream cells (>= {} km2) {} = {:.3} km of stream per km2 of land | distance of a land cell to its nearest stream or the coast: median {:.2} km mean {:.2} quartiles {:.2} / {:.2} p90 {:.2}; to the nearest stream alone: median {:.2} km | Hack: {}",
        land.len(),
        100.0 * land.len() as f64 / N as f64,
        set.relief_radius_km,
        ground::quantile(&relief, 0.5),
        ground::quantile(&relief, 0.25),
        ground::quantile(&relief, 0.75),
        land.iter().map(|&i| map[i]).max().unwrap_or(0),
        set.river_km2,
        near.streams,
        f64::from(near.streams) / land.len().max(1) as f64,
        ground::quantile(&x, 0.5),
        mean_x,
        ground::quantile(&x, 0.25),
        ground::quantile(&x, 0.75),
        ground::quantile(&x, 0.9),
        ground::quantile(&xs, 0.5),
        match hack {
            Some((c, h, r2)) => format!("L = {c:.2} A^{h:.2} km (r2 {r2:.2})"),
            None => "no fit".to_string(),
        }
    ));
    // the distance to the nearest drain as the channel-head area is moved (a printed sensitivity: the realm's `river_km2` stands for streams of a 1 km map; the sources put real
    // channel heads at 1e3 to 1e5 m2, rivers-laws.md section 8): the median distance of a land cell to a cell that drains at least a km2, and the mound N L^2 / 2T it would put at the
    // realm's median recharge and transmissivity (N 0.2416 m/yr, T 7000 m2/yr, printed only to give the scale)
    let mut by_a = String::new();
    for a_km2 in [1u32, 2, 5, 10, 25] {
        let nr = springs_near(map, &d.area, a_km2);
        let mut xa: Vec<f64> = land.iter().map(|&i| f64::from(nr.x_km[i])).collect();
        xa.sort_by(|p, q| p.partial_cmp(q).unwrap());
        let m = ground::quantile(&xa, 0.5);
        by_a.push_str(&format!(" >= {a_km2} km2: {} stream cells, median x {:.2} km (N L^2 / 2T = {:.1} m at L = x, {:.1} m at L = 2x);", nr.streams, m, 0.2416 * (m * 1000.0).powi(2) / (2.0 * 7000.0), 0.2416 * (2.0 * m * 1000.0).powi(2) / (2.0 * 7000.0)));
    }
    lines.push(format!("[springs:{tag}]   the channel-head area moved:{by_a}"));
    (lines, near)
}

/// What the pass found, in the numbers the lead asked for (and Fan's bins), over the land cells of the map and over those whose block's column is land in the realm's own ground.
fn springs_pass_lines(tag: &str, p: &Pass, secs: f64, col_land: &[bool]) -> Vec<String> {
    let (mut all, mut sub) = (Vec::new(), Vec::new());
    let (mut sp_all, mut sp_sub) = (0u32, 0u32);
    let mut overland = 0.0f64;
    for cell in 0..N {
        if p.z[cell] > 0.0 {
            let b = p.block[cell] as usize;
            let d = if p.sol.spring[cell] { 0.0 } else { (p.z[cell] - p.sol.head_m[cell]).max(0.0) };
            all.push(d);
            sp_all += u32::from(p.sol.spring[cell]);
            overland += p.net * p.shed[b];
            if col_land[b] {
                sub.push(d);
                sp_sub += u32::from(p.sol.spring[cell]);
            }
        }
    }
    let fan = ground::fan_bins(&all);
    all.sort_by(|a, b| a.partial_cmp(b).unwrap());
    sub.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let nl = all.len().max(1) as f64;
    let bfi = if p.sol.springs_m3_yr + overland * 1.0e6 > 0.0 { p.sol.springs_m3_yr / (p.sol.springs_m3_yr + overland * 1.0e6) } else { f64::NAN };
    let mut lines = Vec::new();
    lines.push(format!(
        "[springs:{tag}] land {} cells, AT A SPRING (the table at the ground, Fan's WTD = 0) {} = {:.1} % | over the {} land cells whose block's column is land in the realm's own ground: {:.1} %",
        all.len(),
        sp_all,
        100.0 * f64::from(sp_all) / nl,
        sub.len(),
        100.0 * f64::from(sp_sub) / sub.len().max(1) as f64
    ));
    lines.push(format!(
        "[springs:{tag}]   depth to water, m (a spring counts 0): mean {:.1} | p25 {:.2} p50 {:.2} p75 {:.2} p90 {:.1} | shallower than: 0 m (a spring) {:.1} % | 0.25 m {:.1} % | 1 m {:.1} % | 2 m {:.1} % | 3 m {:.1} % | 5 m {:.1} % | 10 m {:.1} % | 20 m {:.1} % | (the {} cells of the column-land subset: p50 {:.2} m, {:.1} % within 1 m)",
        all.iter().sum::<f64>() / nl,
        ground::quantile(&all, 0.25),
        ground::quantile(&all, 0.5),
        ground::quantile(&all, 0.75),
        ground::quantile(&all, 0.9),
        share_le(&all, 1.0e-6),
        share_le(&all, 0.25),
        share_le(&all, 1.0),
        share_le(&all, 2.0),
        share_le(&all, 3.0),
        share_le(&all, 5.0),
        share_le(&all, 10.0),
        share_le(&all, 20.0),
        sub.len(),
        ground::quantile(&sub, 0.5),
        share_le(&sub, 1.0)
    ));
    lines.push(format!("[springs:{tag}]   Fan bins % (0 / 0-.25 / .25-1 / 1-2 / 2-3 / 3-5 / 5-10 / 10-20 / 20-40 / 40-100 / >100 m): {:?}   Fan: {}", fan.iter().map(|x| (x * 10.0).round() / 10.0).collect::<Vec<_>>(), FAN_PRINTED.join(" / ")));
    lines.push(format!(
        "[springs:{tag}]   baseflow index {:.3} | closed {} ({} Newton rounds, scaled residual {:.1e} m, imbalance {:+.1e}, rescue ran {}) | wall {:.1} s | recharge {:.3e} springs {:.3e} coast {:.3e} m3/yr (the coast takes {:.1} % of the recharge)",
        bfi,
        p.sol.converged,
        p.sol.outer,
        p.sol.resid_m,
        p.sol.imbalance(),
        p.sol.rescued,
        secs,
        p.sol.recharge_m3_yr,
        p.sol.springs_m3_yr,
        p.sol.coast_total_m3_yr,
        100.0 * p.sol.coast_total_m3_yr / p.sol.recharge_m3_yr.max(1.0e-300)
    ));
    lines
}

/// The hand check: the mound N L^2 / 2T of a hillslope between a stream and its divide, against what the solver found on this map.
fn springs_hand_lines(tag: &str, p: &Pass, near: &Near, river_km2: u32) -> Vec<String> {
    let land: Vec<usize> = (0..N).filter(|&i| p.z[i] > 0.0).collect();
    let n_i: Vec<f64> = land.iter().map(|&i| p.net * (1.0 - p.shed[p.block[i] as usize])).collect();
    // T with the table at the ground (its greatest: the profile between the ground and the salt water's interface)
    let t_i: Vec<f64> = land.iter().map(|&i| p.profs[p.block[i] as usize].transmissivity(p.z[i], p.z[i], p.delta)).collect();
    let x_m: Vec<f64> = land.iter().map(|&i| 1000.0 * f64::from(near.x_km[i])).collect();
    let dz: Vec<f64> = land.iter().map(|&i| (p.z[i] - f64::from(near.z_drain[i])).max(0.0)).collect();
    let mut xs = x_m.clone();
    xs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let d50 = ground::quantile(&xs, 0.5);
    let (mut nm, mut tm) = (n_i.clone(), t_i.clone());
    let (n50, t50) = (med_f32_64(&mut nm), med_f32_64(&mut tm));
    let mound = |n: f64, t: f64, l: f64| n * l * l / (2.0 * t);
    // the share the formula puts at the ground: the table over the nearest drain at the cell's own distance x on a hillslope of half-width L (the cell's distance capped at L)
    let pred = |l_m: f64| -> f64 {
        let mut k = 0usize;
        for j in 0..land.len() {
            let x = x_m[j].min(l_m);
            let h = n_i[j] * x * (2.0 * l_m - x) / (2.0 * t_i[j].max(1.0e-9));
            if h >= dz[j] {
                k += 1;
            }
        }
        100.0 * k as f64 / land.len().max(1) as f64
    };
    let spring = |j: usize| p.sol.spring[land[j]];
    let solver_share = 100.0 * (0..land.len()).filter(|&j| spring(j)).count() as f64 / land.len().max(1) as f64;
    let mut up: Vec<f64> = (0..land.len()).map(|j| (p.sol.head_m[land[j]] - f64::from(near.z_drain[land[j]])).max(0.0)).collect();
    let mut dzs = dz.clone();
    let (up50, dz50) = (med_f32_64(&mut up), med_f32_64(&mut dzs));
    // streams themselves: the share of the network's cells the solver has at a spring
    let (mut sc, mut ss) = (0u32, 0u32);
    for &i in &land {
        if near.x_km[i] == 0.0 && near.z_drain[i] > 0.0 {
            sc += 1;
            ss += u32::from(p.sol.spring[i]);
        }
    }
    let mut lines = Vec::new();
    lines.push(format!(
        "[springs:{tag}] HAND CHECK: median recharge N {:.4} m/yr, median transmissivity T (table at the ground) {:.0} m2/yr, median distance x of a land cell to its nearest stream or coast {:.2} km | mound N L^2 / 2T with L = that median distance: {:.1} m; with L = twice it (the half-spacing of the hillslope: a uniform hillslope's cells are uniformly spread over 0..L, so the median distance is L/2): {:.1} m | the ground's height over the nearest drain, median {:.0} m | the share of land cells whose own mound N x (2L - x) / 2T reaches that height: {:.1} % (L = median x), {:.1} % (L = 2 x median) | the solver: {:.1} % at a spring, median table height over the nearest drain {:.1} m | stream cells (>= {} km2) at a spring in the solver: {}/{}",
        n50,
        t50,
        d50 / 1000.0,
        mound(n50, t50, d50),
        mound(n50, t50, 2.0 * d50),
        dz50,
        pred(d50),
        pred(2.0 * d50),
        solver_share,
        up50,
        river_km2,
        ss,
        sc
    ));
    // by distance to the nearest drain: where the springs are
    let edges = [0.0, 1.0, 2.0, 3.0, 5.0, 8.0, 1.0e9];
    for k in 0..edges.len() - 1 {
        let (lo, hi) = (edges[k] * 1000.0, edges[k + 1] * 1000.0);
        let js: Vec<usize> = (0..land.len()).filter(|&j| x_m[j] >= lo && x_m[j] < hi).collect();
        if js.is_empty() {
            continue;
        }
        let mut dzb: Vec<f64> = js.iter().map(|&j| dz[j]).collect();
        let mut hb: Vec<f64> = js.iter().map(|&j| n_i[j] * x_m[j] * (2.0 * 2.0 * d50 - x_m[j]).max(0.0) / (2.0 * t_i[j].max(1.0e-9))).collect();
        lines.push(format!(
            "[springs:{tag}]   x in [{:>3.0}, {}) km: {:5} cells, at a spring {:5.1} % | median height over the nearest drain {:7.1} m | median hand mound at that distance (L = 2 x median x) {:7.1} m",
            edges[k],
            if hi > 1.0e8 { "  inf".to_string() } else { format!("{:>5.0}", edges[k + 1]) },
            js.len(),
            100.0 * js.iter().filter(|&&j| spring(j)).count() as f64 / js.len() as f64,
            med_f32_64(&mut dzb),
            med_f32_64(&mut hb)
        ));
    }
    // by the ground's height over the sea, and by the distance to the coast: the share at a spring and the median T and N in each band
    let bands = |name: &str, key: &dyn Fn(usize) -> f64, edges: &[f64], lines: &mut Vec<String>| {
        for k in 0..edges.len() - 1 {
            let js: Vec<usize> = (0..land.len()).filter(|&j| key(j) >= edges[k] && key(j) < edges[k + 1]).collect();
            if js.is_empty() {
                continue;
            }
            let mut tb: Vec<f64> = js.iter().map(|&j| t_i[j]).collect();
            let mut nb: Vec<f64> = js.iter().map(|&j| n_i[j]).collect();
            let mut db: Vec<f64> = js.iter().map(|&j| dz[j]).collect();
            lines.push(format!(
                "[springs:{tag}]   {name} in [{:>6.0}, {}): {:5} cells, at a spring {:5.1} % | median T {:8.0} m2/yr, N {:.4} m/yr, height over the nearest drain {:6.1} m",
                edges[k],
                if edges[k + 1] > 1.0e8 { "   inf".to_string() } else { format!("{:>6.0}", edges[k + 1]) },
                js.len(),
                100.0 * js.iter().filter(|&&j| spring(j)).count() as f64 / js.len() as f64,
                med_f32_64(&mut tb),
                med_f32_64(&mut nb),
                med_f32_64(&mut db)
            ));
        }
    };
    bands("ground height (m)", &|j| p.z[land[j]], &[0.0, 100.0, 300.0, 1000.0, 2000.0, 1.0e9], &mut lines);
    bands("distance to the coast (km)", &|j| f64::from(near.xc_km[land[j]]), &[0.0, 5.0, 10.0, 20.0, 50.0, 1.0e9], &mut lines);
    lines
}

fn med_f32_64(v: &mut Vec<f64>) -> f64 {
    med_f32(v)
}

/// The rock under the springs: by the class of the column's top layer (the mantle's, where it has one), the cells, the share at a spring and the median T and N.
fn springs_class_lines(tag: &str, p: &Pass) -> Vec<String> {
    const NAMES: [&str; 5] = ["crystalline (bare or its mantle)", "lava", "carbonate", "debris", "evaporite"];
    let mut lines = Vec::new();
    for mant in [false, true] {
        for cls in 0..5 {
            let js: Vec<usize> = (0..N).filter(|&i| p.z[i] > 0.0 && class_of(p.top[p.block[i] as usize]) == cls && p.top[p.block[i] as usize].is_mantle() == mant).collect();
            if js.is_empty() {
                continue;
            }
            let sp = js.iter().filter(|&&i| p.sol.spring[i]).count();
            let mut t: Vec<f64> = js.iter().map(|&i| p.profs[p.block[i] as usize].transmissivity(p.z[i], p.z[i], p.delta)).collect();
            let mut n: Vec<f64> = js.iter().map(|&i| p.net * (1.0 - p.shed[p.block[i] as usize])).collect();
            lines.push(format!("[springs:{tag}]   top layer {}{}: {:5} cells, at a spring {:5.1} % | median T {:8.0} m2/yr, median N {:.4} m/yr", NAMES[cls], if mant { " [mantle]" } else { "" }, js.len(), 100.0 * sp as f64 / js.len() as f64, med_f32_64(&mut t), med_f32_64(&mut n)));
        }
    }
    lines
}

/// The epoch's arms (see the block's head) under each law: the realm's own `ground_pass_with` on each map.
fn springs_epoch(r: &Realm, t: usize, height: &[i16], out: &mut Vec<String>) {
    let tt = t.min(EPOCHS - 1);
    let old = r.world.above[tt].clone();
    let zc: Vec<f64> = r.cols.iter().map(|c| f64::from(old[c.cell])).collect();
    let patch: Vec<i16> = r.datum_map(&zc).iter().map(|&v| f64::from(v).round().clamp(-30000.0, 30000.0) as i16).collect();
    let arms: [(&str, &str, &[i16]); 3] = [
        ("R", "the realm's own ground (its columns laid planar between their centres, its own coast)", height),
        ("O", "the old geology's 1 km map, valleys resolved", &old),
        ("P", "the old geology's map taken at the columns' cells and laid planar between them", &patch),
    ];
    let col_land: Vec<bool> = r.cols.iter().map(|c| height[c.cell] > 0).collect();
    let laws = springs_laws(&r.set.ground);
    let sky = ["humid", "arid", "mild"][r.sky_index(t)];
    out.push(format!("[springs] ===== epoch {t} ({sky} sky), N = {} km: three maps, one solver =====", r.set.grid_n));
    let dump_dir = std::env::var("SPRINGS_DUMP").ok();
    let net = r.runoff_of(0, t);
    for (law_name, set) in &laws {
        out.push(format!("[springs] ----- laws {law_name}: mantle {}, storm {} -----", set.mantle, match set.storm_by_sky {
            Some(s) => format!("Weibull {:.1} by sky: humid {:.2}, arid {:.2}, mild {:.2} mm/h", s[0].shape, s[0].mean_mm_h, s[1].mean_mm_h, s[2].mean_mm_h),
            None => format!("{} {:.2} mm/h", if set.storm.shape == 1.0 { "exponential" } else { "Weibull" }, set.storm.mean_mm_h),
        }));
        let mut passes: Vec<(&str, Pass)> = Vec::new();
        for (arm, what, map) in &arms {
            let clock = Instant::now();
            let pass = r.ground_pass_with(set, t, map, false, None);
            let secs = clock.elapsed().as_secs_f64();
            let tag = format!("t{t} {law_name} {arm}");
            out.push(format!("[springs:{tag}] arm {arm}: {what}"));
            if *law_name == "picked" {
                let (ml, _near) = springs_map_lines(&format!("t{t} {arm}"), map, &r.set, net);
                out.extend(ml);
            }
            out.extend(springs_pass_lines(&tag, &pass, secs, &col_land));
            if *law_name == "picked" {
                let d = drain_map(map, net, &r.set);
                let near = springs_near(map, &d.area, r.set.river_km2);
                out.extend(springs_hand_lines(&tag, &pass, &near, r.set.river_km2));
                out.extend(springs_class_lines(&tag, &pass));
            }
            passes.push((arm, pass));
        }
        // the two maps' land: how many land cells of O stand in a block whose column is sea in the realm's own ground (their rock is the sea column's)
        if *law_name == "picked" {
            let n_o = (0..N).filter(|&i| arms[1].2[i] > 0).count();
            let n_o_sea = (0..N).filter(|&i| arms[1].2[i] > 0 && !col_land[r.col_of_cell(i)]).count();
            let n_r = (0..N).filter(|&i| arms[0].2[i] > 0).count();
            let both = (0..N).filter(|&i| arms[0].2[i] > 0 && arms[1].2[i] > 0).count();
            out.push(format!("[springs] land cells: R {n_r}, O {n_o} (of which {n_o_sea} in a block whose column is sea in the realm's ground), both {both}"));
        }
        // the dump of the inputs, for the levers
        if let Some(dir) = &dump_dir {
            let p = &passes[0].1;
            let f = |a: &[f64]| a.iter().map(|x| format!("{x:e}")).collect::<Vec<_>>().join(" ");
            let mut o = String::new();
            o.push_str(&format!("net {:e}\ndelta {:e}\n", p.net, p.delta));
            o.push_str(&format!("block {}\n", p.block.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ")));
            o.push_str(&format!("shed {}\n", f(&p.shed)));
            o.push_str(&format!("top {}\n", p.top.iter().map(|&l| lith_code(l).to_string()).collect::<Vec<_>>().join(" ")));
            o.push_str(&format!("colland {}\n", col_land.iter().map(|&b| u8::from(b).to_string()).collect::<Vec<_>>().join(" ")));
            for pr in &p.profs {
                let (d, i, j, w) = pr.tables();
                o.push_str(&format!("profile {}|{}|{}|{}\n", f(d), f(i), f(j), f(w)));
            }
            for (arm, _, map) in &arms {
                o.push_str(&format!("map {arm} {}\n", map.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ")));
            }
            let _ = std::fs::create_dir_all(dir);
            let _ = std::fs::write(format!("{dir}/springs-{law_name}-t{t}.txt"), o);
        }
    }
    // Hack on the maps once more is in the picked law's lines; the comparison of the two big-scale grounds
    let corr = {
        let a: Vec<f64> = (0..N).filter(|&i| arms[1].2[i] > 0 && arms[0].2[i] > 0).map(|i| f64::from(arms[0].2[i])).collect();
        let b: Vec<f64> = (0..N).filter(|&i| arms[1].2[i] > 0 && arms[0].2[i] > 0).map(|i| f64::from(arms[1].2[i])).collect();
        let (ma, mb) = (a.iter().sum::<f64>() / a.len().max(1) as f64, b.iter().sum::<f64>() / b.len().max(1) as f64);
        let sab: f64 = a.iter().zip(&b).map(|(x, y)| (x - ma) * (y - mb)).sum();
        let (saa, sbb): (f64, f64) = (a.iter().map(|x| (x - ma) * (x - ma)).sum(), b.iter().map(|y| (y - mb) * (y - mb)).sum());
        (sab / (saa * sbb).sqrt(), ma, mb)
    };
    out.push(format!("[springs] over the cells that are land in both R and O: correlation of the two heights {:.3}, mean height R {:.0} m, O {:.0} m", corr.0, corr.1, corr.2));
}

/// The hook `shadow_hook` calls first (see the block's head).
pub(super) fn springs_hook(r: &Realm, t: usize, height: &[i16]) {
    SPRINGS.with(|cell| {
        let mut guard = cell.borrow_mut();
        let Some(run) = guard.as_mut() else { return };
        if !run.epochs.contains(&t) {
            return;
        }
        let mut lines: Vec<String> = Vec::new();
        springs_epoch(r, t, height, &mut lines);
        for l in lines {
            eprintln!("{l}");
            run.out.push_str(&l);
            run.out.push('\n');
        }
    });
}

#[test]
#[ignore = "N=8 seed 22 (N by env): ONE play (ground water on, ONE WATER off, mantle off) and at the epochs SPRINGS_EPOCHS (default 23, the present) the ground-water pass on three 1 km maps (the realm's own, the old geology's, the old geology's at the columns laid planar) under the picked laws, the storm alone and today's; writes target/planet-cache/springs-n8.txt (SPRINGS_DUMP=<dir> keeps the inputs)"]
fn n8_seed_22_springs_on_the_resolved_map() {
    let _g = heavy();
    let n = std::env::var("N").ok().and_then(|v| v.parse::<i32>().ok()).unwrap_or(8);
    let epochs: Vec<usize> = std::env::var("SPRINGS_EPOCHS").ok().map(|v| v.split(',').filter_map(|x| x.trim().parse().ok()).collect()).unwrap_or_else(|| vec![EPOCHS - 1]);
    springs_install(epochs.clone());
    // (11-28: the water is the default; this play is the one whose ground water is on and whose ONE WATER, mantle and storm by sky are off, so those arms are put by hand: `first_water_n`)
    let (_real, secs) = played(22, &first_water_n(n));
    let text = springs_take();
    let head = format!("[springs] seed 22 N={n}: ONE play of the history (ground water on, ONE WATER off, mantle off), {secs:.0} s wall; the arms were run at epochs {epochs:?} on that play's own stacks and sky\n");
    let _ = std::fs::write(format!("target/planet-cache/springs-n{n}.txt"), format!("{head}{text}"));
    assert!(!text.is_empty(), "the hook ran at the asked epochs");
}

// ---------------------------------------------------------------------------
// The springs test's levers: the dumped passes (SPRINGS_DUMP of the run above) solved again with one input moved at a time. These are SENSITIVITIES, printed to say what the
// table's height over the ground depends on; none is a law, none is tuned toward a benchmark, and nothing is asserted against one.
// ---------------------------------------------------------------------------

struct SpringsDump {
    net: f64,
    delta: f64,
    block: Vec<u32>,
    shed: Vec<f64>,
    top: Vec<Lith>,
    /// Whether each column is land in the realm's own ground at the epoch.
    colland: Vec<bool>,
    profs: Vec<ground::Profile>,
    maps: Vec<(String, Vec<i16>)>,
}

fn springs_read(path: &str) -> SpringsDump {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let nums = |s: &str| -> Vec<f64> { s.split_whitespace().map(|x| x.parse::<f64>().expect("a number")).collect() };
    let mut d = SpringsDump { net: 0.0, delta: 0.0, block: Vec::new(), shed: Vec::new(), top: Vec::new(), colland: Vec::new(), profs: Vec::new(), maps: Vec::new() };
    for line in text.lines() {
        let (key, rest) = line.split_once(' ').unwrap_or((line, ""));
        match key {
            "net" => d.net = rest.trim().parse().unwrap(),
            "delta" => d.delta = rest.trim().parse().unwrap(),
            "block" => d.block = rest.split_whitespace().map(|x| x.parse().unwrap()).collect(),
            "shed" => d.shed = nums(rest),
            "top" => d.top = rest.split_whitespace().map(|x| lith_of_code(x.parse().unwrap())).collect(),
            "colland" => d.colland = rest.split_whitespace().map(|x| x == "1").collect(),
            "profile" => {
                let p: Vec<Vec<f64>> = rest.split('|').map(nums).collect();
                d.profs.push(ground::Profile::from_tables(p[0].clone(), p[1].clone(), p[2].clone(), p[3].clone()));
            }
            "map" => {
                let (name, v) = rest.split_once(' ').unwrap();
                d.maps.push((name.to_string(), v.split_whitespace().map(|x| x.parse().unwrap()).collect()));
            }
            _ => {}
        }
    }
    d
}

/// One pass of a dumped record on one of its maps with the recharge times `rs` and every profile's transmissivity (and its integral) times `ts`.
fn springs_solve_dump(d: &SpringsDump, block: &[u32], map: &[i16], rs: f64, ts: f64, nu: &ground::Numerics) -> (Pass, f64) {
    let z: Vec<f64> = map.iter().map(|&v| f64::from(v)).collect();
    let profs: Vec<ground::Profile> = d
        .profs
        .iter()
        .map(|p| {
            let (dd, i, j, w) = p.tables();
            ground::Profile::from_tables(dd.to_vec(), i.iter().map(|x| x * ts).collect(), j.iter().map(|x| x * ts).collect(), w.to_vec())
        })
        .collect();
    // (a recharge scaled by rs is a shed of 1 - rs (1 - shed): what does not soak in runs over the ground)
    let shed: Vec<f64> = d.shed.iter().map(|s| 1.0 - rs * (1.0 - s)).collect();
    let rech: Vec<f64> = (0..N).map(|c| if z[c] > 0.0 { d.net * (1.0 - shed[block[c] as usize]) } else { 0.0 }).collect();
    let grid = ground::Grid { w: W as usize, h: H as usize, dx_m: 1000.0, z_m: &z, block, recharge_m_yr: &rech };
    let clock = Instant::now();
    let sol = ground::solve(&grid, &profs, d.delta, nu, None);
    let secs = clock.elapsed().as_secs_f64();
    (Pass { net: d.net, z, block: block.to_vec(), profs, k_inf: Vec::new(), shed, delta: d.delta, sol, top: d.top.clone() }, secs)
}

#[test]
#[ignore = "the dumped passes of the springs test (SPRINGS_DUMP, default target/planet-cache/springs-dump-n8; SPRINGS_T epoch, default 23) solved again with the recharge and the transmissivity scaled, one at a time, on the three maps; writes target/planet-cache/springs-levers[-<SPRINGS_LAWS>].txt (SPRINGS_LAWS: a comma list of picked, storm-only, today)"]
fn springs_replay_the_dumped_passes_with_levers() {
    let dir = std::env::var("SPRINGS_DUMP").unwrap_or_else(|_| "target/planet-cache/springs-dump-n8".to_string());
    let t: usize = std::env::var("SPRINGS_T").ok().and_then(|v| v.parse().ok()).unwrap_or(EPOCHS - 1);
    let mut out = String::new();
    let mut line = |s: String| {
        eprintln!("{s}");
        out.push_str(&s);
        out.push('\n');
    };
    let nu = ground::Numerics::default();
    let levers: [(&str, f64, f64); 9] = [("as run", 1.0, 1.0), ("recharge x 0.5", 0.5, 1.0), ("recharge x 0.2", 0.2, 1.0), ("recharge x 0.1", 0.1, 1.0), ("recharge x 0.01", 0.01, 1.0), ("T x 10", 1.0, 10.0), ("T x 100", 1.0, 100.0), ("T x 0.1", 1.0, 0.1), ("recharge x 0.1, T x 10", 0.1, 10.0)];
    let only = std::env::var("SPRINGS_LAWS").ok();
    for law in ["picked", "storm-only", "today"] {
        if only.as_deref().is_some_and(|o| !o.split(',').any(|x| x == law)) {
            continue;
        }
        let path = format!("{dir}/springs-{law}-t{t}.txt");
        if !std::path::Path::new(&path).exists() {
            continue;
        }
        let d = springs_read(&path);
        line(format!("[levers] ===== laws {law}, epoch {t}: net water {:.3} m/yr =====", d.net));
        // the rock of a cell from the nearest column that is LAND in the realm's own ground (a cell of the old map that is land where the realm's block is sea would otherwise
        // carry the sea column's rock: pillow lava and sea-floor debris)
        let ncol = d.profs.len();
        let n_blk = [1, 2, 4, 8, 16, 32].into_iter().find(|&n| ((W / n) * (H / n)) as usize == ncol).expect("the column grid");
        let (nx, ny) = ((W / n_blk) as usize, (H / n_blk) as usize);
        let land_cols: Vec<usize> = (0..ncol).filter(|&c| d.colland[c]).collect();
        let block_land: Vec<u32> = (0..N)
            .map(|cell| {
                let c = d.block[cell] as usize;
                if d.colland[c] {
                    return c as u32;
                }
                let (cx, cy) = ((cell as i32 % W) as f64 / f64::from(n_blk), (cell as i32 / W) as f64 / f64::from(n_blk));
                *land_cols.iter().min_by(|&&a, &&b| {
                    let da = ((a % nx) as f64 + 0.5 - cx).powi(2) + ((a / nx).min(ny - 1) as f64 + 0.5 - cy).powi(2);
                    let db = ((b % nx) as f64 + 0.5 - cx).powi(2) + ((b / nx).min(ny - 1) as f64 + 0.5 - cy).powi(2);
                    da.partial_cmp(&db).unwrap()
                }).unwrap() as u32
            })
            .collect();
        // the cells every map calls land over a column that is land in the realm's own ground: the same cells, the same rock, in every arm
        let common: Vec<bool> = (0..N).map(|i| d.maps.iter().all(|(_, m)| m[i] > 0) && d.colland[d.block[i] as usize]).collect();
        let mut jobs: Vec<(String, &str, &Vec<i16>, f64, f64, &[u32])> = Vec::new();
        for (arm, map) in &d.maps {
            for (name, rs, ts) in levers {
                jobs.push((name.to_string(), arm.as_str(), map, rs, ts, d.block.as_slice()));
            }
        }
        for (arm, map) in &d.maps {
            for (name, rs, ts) in [("as run, land rock", 1.0, 1.0), ("T x 10, land rock", 1.0, 10.0)] {
                jobs.push((name.to_string(), arm.as_str(), map, rs, ts, block_land.as_slice()));
            }
        }
        for (name, arm, map, rs, ts, blk) in jobs {
            {
                let (p, secs) = springs_solve_dump(&d, blk, map, rs, ts, &nu);
                let mut depths: Vec<f64> = (0..N).filter(|&i| p.z[i] > 0.0).map(|i| if p.sol.spring[i] { 0.0 } else { (p.z[i] - p.sol.head_m[i]).max(0.0) }).collect();
                let nl = depths.len().max(1) as f64;
                let springs = (0..N).filter(|&i| p.z[i] > 0.0 && p.sol.spring[i]).count();
                depths.sort_by(|a, b| a.partial_cmp(b).unwrap());
                let overland: f64 = (0..N).filter(|&i| p.z[i] > 0.0).map(|i| p.net * p.shed[p.block[i] as usize]).sum::<f64>() * 1.0e6;
                let bfi = p.sol.springs_m3_yr / (p.sol.springs_m3_yr + overland).max(1.0e-300);
                let cm: Vec<usize> = (0..N).filter(|&i| common[i] && p.z[i] > 0.0).collect();
                let c_sp = cm.iter().filter(|&&i| p.sol.spring[i]).count();
                let mut c_depth: Vec<f64> = cm.iter().map(|&i| if p.sol.spring[i] { 0.0 } else { (p.z[i] - p.sol.head_m[i]).max(0.0) }).collect();
                c_depth.sort_by(|a, b| a.partial_cmp(b).unwrap());
                line(format!(
                    "[levers] {law:<10} map {arm} {name:<24}: COMMON cells {:5}: at a spring {:5.1} %, depth p50 {:6.2} p75 {:6.1} m || all land {:5} at a spring {:5.1} % | depth p50 {:7.2} p75 {:7.2} p90 {:7.1} m, within 1 m {:5.1} % | BFI {:.3} | closed {} ({} rounds, resid {:.1e} m, imbalance {:+.1e}) {:.1} s",
                    cm.len(),
                    100.0 * c_sp as f64 / cm.len().max(1) as f64,
                    ground::quantile(&c_depth, 0.5),
                    ground::quantile(&c_depth, 0.75),
                    depths.len(),
                    100.0 * springs as f64 / nl,
                    ground::quantile(&depths, 0.5),
                    ground::quantile(&depths, 0.75),
                    ground::quantile(&depths, 0.9),
                    share_le(&depths, 1.0),
                    bfi,
                    p.sol.converged,
                    p.sol.outer,
                    p.sol.resid_m,
                    p.sol.imbalance(),
                    secs
                ));
            }
        }
    }
    let _ = std::fs::write(format!("target/planet-cache/springs-levers{}.txt", only.as_deref().map_or(String::new(), |o| format!("-{o}"))), out);
}

#[test]
#[ignore = "the dumped passes of the springs test (SPRINGS_DUMP, default target/planet-cache/springs-dump-n8; SPRINGS_T epoch, default 23; SPRINGS_LAWS default picked): each map's own numbers, the pass as dumped and the hand check with its bands, by the ground's height and by the distance to the coast; writes target/planet-cache/springs-bands.txt"]
fn springs_replay_the_hand_check_and_the_bands() {
    let dir = std::env::var("SPRINGS_DUMP").unwrap_or_else(|_| "target/planet-cache/springs-dump-n8".to_string());
    let t: usize = std::env::var("SPRINGS_T").ok().and_then(|v| v.parse().ok()).unwrap_or(EPOCHS - 1);
    let law = std::env::var("SPRINGS_LAWS").unwrap_or_else(|_| "picked".to_string());
    let d = springs_read(&format!("{dir}/springs-{law}-t{t}.txt"));
    let set = Settings { grid_n: 8, ..Settings::default() };
    let nu = ground::Numerics::default();
    let mut out = String::new();
    for (arm, map) in &d.maps {
        let (p, secs) = springs_solve_dump(&d, &d.block, map, 1.0, 1.0, &nu);
        let tag = format!("t{t} {law} {arm}");
        let (ml, _) = springs_map_lines(&tag, map, &set, d.net);
        let dr = drain_map(map, d.net, &set);
        let near = springs_near(map, &dr.area, set.river_km2);
        let colland = &d.colland;
        for l in ml.into_iter().chain(springs_pass_lines(&tag, &p, secs, colland)).chain(springs_hand_lines(&tag, &p, &near, set.river_km2)).chain(springs_class_lines(&tag, &p)) {
            eprintln!("{l}");
            out.push_str(&l);
            out.push('\n');
        }
    }
    let _ = std::fs::write("target/planet-cache/springs-bands.txt", out);
}

// ===========================================================================
// THE HILLSLOPE INSIDE THE CELL (`ground::Hillslope`, `Set::hillslope`; the lead's order of 11-28 and his amendment): the springs test's three maps with the rule off and on
// ===========================================================================
//
// The three maps of the springs test (R: the realm's own ground; O: the old geology's 1 km map, valleys resolved; P: O taken at the columns' cells and laid planar),
// the picked laws (the weathered mantle on, the Weibull storm by sky), the same solver, once with `Set::hillslope` None and once with `ground::Hillslope::default()` (a
// lifeless diffusivity, the abiotic critical gradient, Roering's nonlinear profile). The rule is the realm's own code path (`ground_pass_with`); its erosion rate is the
// realm's relief law's for the cell's column (`Realm::hillslope_e_m_yr`). Nothing is asserted against a benchmark and nothing is tuned: every number is printed beside the
// benchmark's. THE SHARE OF LAND AT THE GROUND is the area-weighted sum of the cells' saturated shares (a cell's hillslope is sampled at `HILL_K` points of equal length;
// a cell without the rule counts 1 where its table stands at the ground and 0 elsewhere); the depth to water of the land is the same samples'. The play writes a dump
// (HILL_DUMP) with which the replay below solves the same passes again, with the sensitivities.
//
// Run: cd target/planet-cache/geolab-d && N=8 HILL_EPOCHS=8,16,23 CARGO_TARGET_DIR=target/planet-cache/geolab-target-springs TMPDIR=target/planet-cache cargo test --offline --release --lib -- chem::realm::ground_water::tests::n8_seed_22_hillslope --ignored --nocapture --test-threads=1

struct HillRun {
    epochs: Vec<usize>,
    dir: String,
    out: String,
}

thread_local! {
    static HILL: RefCell<Option<HillRun>> = const { RefCell::new(None) };
}

const HILL_CLASSES: [&str; 5] = ["crystalline (bare or its mantle)", "lava", "carbonate", "debris", "evaporite"];

/// The benchmarks, printed beside every table.
const HILL_BENCH: &str = "Fan 2013: 14.5-15.7 % at the ground (WTD = 0), 39.4-43.4 % within 5 m, 51.1-55.2 % within 10 m (Table S3 sums); Beck 2013 baseflow index 0.49-0.77; NW France (Abherve 2023, 24 catchments): mound 0.4-4.7 m, median 1.4 m";

/// Points of a hillslope each land cell is sampled at.
const HILL_K: usize = 20;

/// The arms of an epoch: R, O, P as the springs test makes them (`springs_epoch`).
fn hill_arms(r: &Realm, t: usize, height: &[i16]) -> Vec<(&'static str, Vec<i16>)> {
    let tt = t.min(EPOCHS - 1);
    let old = r.world.above[tt].clone();
    let zc: Vec<f64> = r.cols.iter().map(|c| f64::from(old[c.cell])).collect();
    let patch: Vec<i16> = r.datum_map(&zc).iter().map(|&v| f64::from(v).round().clamp(-30000.0, 30000.0) as i16).collect();
    vec![("R", height.to_vec()), ("O", old), ("P", patch)]
}

/// The depth to water of the land, m, at `HILL_K` points of every land cell: a cell with a drain at the points of its hillslope (its table's parabola over its ground's
/// profile; or, where the regional flow holds the table under its streams, flat under them); a cell without one its one depth (0 at a spring) at every point. Equal weights.
fn hill_depths(p: &Pass, e_cell: &[f64], hill: Option<&ground::Hillslope>) -> Vec<f64> {
    let dr = hill.map(|h| h.drains(&p.z, e_cell));
    let mut out = Vec::new();
    for i in 0..N {
        if p.z[i] <= 0.0 {
            continue;
        }
        match (hill, &dr) {
            (Some(_), Some(d)) if d.stage_m[i].is_finite() => {
                let law = d.law_at(i);
                if p.sol.hill_nt[i] > 0.0 {
                    out.extend(law.depth_profile_m(e_cell[i], p.sol.hill_nt[i], HILL_K));
                } else {
                    out.extend(law.depth_profile_under_stage_m(e_cell[i], d.stage_m[i], p.sol.head_m[i], HILL_K));
                }
            }
            _ => {
                let d = if p.sol.spring[i] { 0.0 } else { (p.z[i] - p.sol.head_m[i]).max(0.0) };
                out.extend(std::iter::repeat(d).take(HILL_K));
            }
        }
    }
    out
}

/// A cell's share of its own area at the ground: the saturated share of its hillslope where it has a drain, 1 or 0 (a spring or not) where it has none.
fn hill_sat_of(p: &Pass, e_cell: &[f64], i: usize, hill: Option<&ground::Hillslope>) -> f64 {
    if hill.is_some() && !e_cell.is_empty() && e_cell[i].is_finite() && e_cell[i] > 0.0 { p.sol.hill_sat[i] } else { f64::from(u8::from(p.sol.spring[i])) }
}

/// The headline of a pass (compact): the share of land at the ground, the depth to water's quartiles, within 5 and 10 m, the baseflow index, the closure, the wall time.
fn hill_summary_line(tag: &str, p: &Pass, e_cell: &[f64], hill: Option<&ground::Hillslope>, secs: f64) -> String {
    let land: Vec<usize> = (0..N).filter(|&i| p.z[i] > 0.0).collect();
    let nl = land.len().max(1) as f64;
    let sat: f64 = land.iter().map(|&i| hill_sat_of(p, e_cell, i, hill)).sum();
    let flagged = land.iter().filter(|&&i| p.sol.spring[i]).count();
    let mut d = hill_depths(p, e_cell, hill);
    d.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let overland: f64 = land.iter().map(|&i| p.net * p.shed[p.block[i] as usize]).sum::<f64>() * 1.0e6;
    let bfi = p.sol.springs_m3_yr / (p.sol.springs_m3_yr + overland).max(1.0e-300);
    // the cells the rule applies to: how many have any saturated stretch, and the cells' own share of the land at the ground that they hold
    let rule: Vec<usize> = land.iter().copied().filter(|&i| hill.is_some() && !e_cell.is_empty() && e_cell[i].is_finite() && e_cell[i] > 0.0).collect();
    let some = rule.iter().filter(|&&i| p.sol.hill_sat[i] > 0.0).count();
    let rule_sat: f64 = rule.iter().map(|&i| p.sol.hill_sat[i]).sum();
    format!(
        "[hill:{tag}] AT THE GROUND {:.1} % of the land (cells whole-saturated or springs {:.1} %; the rule's {} cells: {} with a saturated stretch, holding {:.3} % of the land at the ground) | depth p25 {:.2} p50 {:.2} p75 {:.2} p90 {:.1} m | within 5 m {:.1} %, 10 m {:.1} % | BFI {:.3} | closed {} ({} rounds, resid {:.1e} m, imbalance {:+.1e}, rescue {}) | {:.1} s",
        100.0 * sat / nl,
        100.0 * flagged as f64 / nl,
        rule.len(),
        some,
        100.0 * rule_sat / nl,
        ground::quantile(&d, 0.25),
        ground::quantile(&d, 0.5),
        ground::quantile(&d, 0.75),
        ground::quantile(&d, 0.9),
        share_le(&d, 5.0),
        share_le(&d, 10.0),
        bfi,
        p.sol.converged,
        p.sol.outer,
        p.sol.resid_m,
        p.sol.imbalance(),
        p.sol.rescued,
        secs
    )
}

/// One pass's numbers in the lead's order: the share at the ground, the depth to water's quartiles and its shares within 5 and 10 m, Fan's bins, the baseflow index, the
/// closure, the rounds, the residual, the wall time and, with the rule on, what its drains did.
fn hill_pass_lines(tag: &str, p: &Pass, e_cell: &[f64], hill: Option<&ground::Hillslope>, secs: f64) -> Vec<String> {
    let land: Vec<usize> = (0..N).filter(|&i| p.z[i] > 0.0).collect();
    let nl = land.len().max(1) as f64;
    let sat: f64 = land.iter().map(|&i| hill_sat_of(p, e_cell, i, hill)).sum();
    let flagged = land.iter().filter(|&&i| p.sol.spring[i]).count();
    let mut all = hill_depths(p, e_cell, hill);
    let fan = ground::fan_bins(&all);
    all.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let sampled_zero = share_le(&all, 1.0e-9);
    // the cell's own depth as the lead defines it: the mean over the unsaturated part under a cell with a drain, 0 at a spring, ground less head elsewhere
    let mut cell_depth: Vec<f64> = land
        .iter()
        .map(|&i| if hill.is_some() && !e_cell.is_empty() && e_cell[i].is_finite() && e_cell[i] > 0.0 { p.sol.hill_depth_m[i] } else if p.sol.spring[i] { 0.0 } else { (p.z[i] - p.sol.head_m[i]).max(0.0) })
        .collect();
    cell_depth.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let overland: f64 = land.iter().map(|&i| p.net * p.shed[p.block[i] as usize]).sum::<f64>() * 1.0e6;
    let bfi = if p.sol.springs_m3_yr + overland > 0.0 { p.sol.springs_m3_yr / (p.sol.springs_m3_yr + overland) } else { f64::NAN };
    let mut lines = Vec::new();
    lines.push(format!(
        "[hill:{tag}] land {} cells: AT THE GROUND {:.1} % of the land (the area-weighted sum of the cells' saturated shares; {:.1} % of the depth samples are nil) | cells whose whole hillslope is saturated or whose table stands at the ground: {} = {:.1} % | depth to water m over the samples p25 {:.2} p50 {:.2} p75 {:.2} p90 {:.1} mean {:.1} | within 0.25 m {:.1} %, 1 m {:.1} %, 2 m {:.1} %, 3 m {:.1} %, 5 m {:.1} %, 10 m {:.1} %, 20 m {:.1} %",
        land.len(),
        100.0 * sat / nl,
        sampled_zero,
        flagged,
        100.0 * flagged as f64 / nl,
        ground::quantile(&all, 0.25),
        ground::quantile(&all, 0.5),
        ground::quantile(&all, 0.75),
        ground::quantile(&all, 0.9),
        all.iter().sum::<f64>() / all.len().max(1) as f64,
        share_le(&all, 0.25),
        share_le(&all, 1.0),
        share_le(&all, 2.0),
        share_le(&all, 3.0),
        share_le(&all, 5.0),
        share_le(&all, 10.0),
        share_le(&all, 20.0)
    ));
    lines.push(format!("[hill:{tag}]   Fan bins % (0 / 0-.25 / .25-1 / 1-2 / 2-3 / 3-5 / 5-10 / 10-20 / 20-40 / 40-100 / >100 m): {:?}   Fan: {}", fan.iter().map(|x| (x * 10.0).round() / 10.0).collect::<Vec<_>>(), FAN_PRINTED.join(" / ")));
    lines.push(format!(
        "[hill:{tag}]   the cell's own depth (mean under its unsaturated part, a saturated cell 0): p25 {:.2} p50 {:.2} p75 {:.2} p90 {:.1} m",
        ground::quantile(&cell_depth, 0.25),
        ground::quantile(&cell_depth, 0.5),
        ground::quantile(&cell_depth, 0.75),
        ground::quantile(&cell_depth, 0.9)
    ));
    lines.push(format!(
        "[hill:{tag}]   baseflow index {:.3} | closed {} ({} Newton rounds, scaled residual {:.1e} m, imbalance {:+.1e}, rescue ran {}) | wall {:.1} s | m3/yr: recharge {:.4e} springs {:.4e} (of which the streams' drains {:.4e} = {:.1} %) coast {:.4e} ({:.1} % of the recharge)",
        bfi,
        p.sol.converged,
        p.sol.outer,
        p.sol.resid_m,
        p.sol.imbalance(),
        p.sol.rescued,
        secs,
        p.sol.recharge_m3_yr,
        p.sol.springs_m3_yr,
        p.sol.streams_m3_yr,
        100.0 * p.sol.streams_m3_yr / p.sol.springs_m3_yr.max(1.0e-300),
        p.sol.coast_total_m3_yr,
        100.0 * p.sol.coast_total_m3_yr / p.sol.recharge_m3_yr.max(1.0e-300)
    ));
    if let Some(h) = hill {
        let dr = h.drains(&p.z, e_cell);
        let rule: Vec<usize> = land.iter().copied().filter(|&i| dr.stage_m[i].is_finite()).collect();
        let on: Vec<usize> = rule.iter().copied().filter(|&i| p.sol.hill_nt[i] > 0.0).collect();
        let mut mound: Vec<f64> = on.iter().map(|&i| 0.5 * p.sol.hill_nt[i] * dr.l_m[i] * dr.l_m[i]).collect();
        mound.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let sat_rule: f64 = rule.iter().map(|&i| p.sol.hill_sat[i]).sum();
        let some = rule.iter().filter(|&&i| p.sol.hill_sat[i] > 0.0).count();
        let whole = rule.iter().filter(|&&i| p.sol.hill_sat[i] >= 1.0).count();
        let non_rule_sp = land.iter().filter(|&&i| !dr.stage_m[i].is_finite() && p.sol.spring[i]).count();
        lines.push(format!(
            "[hill:{tag}]   THE RULE: L {} m, K {:.1e} m2/yr, S_c {}, rho {}, min shed {} | drains in {} cells = {:.1} % of the land (the rest keep the regional table) | the cells' table stands over their streams' stage in {} of them | over the rule's cells: mean saturated share {:.3} (some of the hillslope in {}, all of it in {}) | the rest of the land at a spring: {} cells | mound N L^2/2T over the {} cells: quartiles {:.3} / {:.3} / {:.3} m (NW France: 0.4-4.7, median 1.4)",
            h.length_m,
            h.diffusivity_m2_yr,
            h.critical_gradient,
            h.density_ratio,
            h.min_shed,
            rule.len(),
            100.0 * rule.len() as f64 / nl,
            on.len(),
            sat_rule / rule.len().max(1) as f64,
            some,
            whole,
            non_rule_sp,
            on.len(),
            ground::quantile(&mound, 0.25),
            ground::quantile(&mound, 0.5),
            ground::quantile(&mound, 0.75)
        ));
    }
    lines
}

/// By the class of the column's top layer: how many cells the rule applies to and, over them, the share whose hillslope the law's own thresholds call saturated, with T the cell's
/// greatest (the table at the ground): at its foot (`N L / T > S(L)`: some of it), to its top (`N L^2 / 2T >= R`), and the linear form's `N/T >= (rho_r/rho_s) E / K`; and what the
/// solver found (the area-weighted saturated share of the class).
fn hill_class_lines(tag: &str, p: &Pass, e_cell: &[f64], hill: &ground::Hillslope) -> Vec<String> {
    let mut lines = Vec::new();
    let dr = hill.drains(&p.z, e_cell);
    for mant in [false, true] {
        for cls in 0..5 {
            let js: Vec<usize> = (0..N).filter(|&i| p.z[i] > 0.0 && class_of(p.top[p.block[i] as usize]) == cls && p.top[p.block[i] as usize].is_mantle() == mant).collect();
            if js.is_empty() {
                continue;
            }
            let name = format!("{}{}", HILL_CLASSES[cls], if mant { " [mantle]" } else { "" });
            let rule: Vec<usize> = js.iter().copied().filter(|&i| e_cell[i].is_finite() && e_cell[i] > 0.0).collect();
            let nt = |i: usize| {
                let b = p.block[i] as usize;
                p.net * (1.0 - p.shed[b]) / p.profs[b].transmissivity(p.z[i], p.z[i], p.delta).max(1.0e-12)
            };
            let lin = rule.iter().filter(|&&i| nt(i) >= hill.density_ratio * e_cell[i] / hill.diffusivity_m2_yr).count();
            let foot = rule.iter().filter(|&&i| nt(i) * dr.l_m[i] > dr.law_at(i).gradient(e_cell[i], 1.0)).count();
            let whole = rule.iter().filter(|&&i| 0.5 * nt(i) * dr.l_m[i] * dr.l_m[i] >= dr.law_at(i).relief_m(e_cell[i])).count();
            let mut r_nt: Vec<f64> = rule.iter().map(|&i| nt(i)).collect();
            let mut r_ed: Vec<f64> = rule.iter().map(|&i| hill.density_ratio * e_cell[i] / hill.diffusivity_m2_yr).collect();
            let mut r_ss: Vec<f64> = rule.iter().map(|&i| dr.law_at(i).relief_m(e_cell[i]) / (hill.critical_gradient * dr.l_m[i])).collect();
            r_nt.sort_by(|a, b| a.partial_cmp(b).unwrap());
            r_ed.sort_by(|a, b| a.partial_cmp(b).unwrap());
            r_ss.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let sat_class: f64 = js.iter().map(|&i| hill_sat_of(p, e_cell, i, Some(hill))).sum();
            let sat_rule: f64 = rule.iter().map(|&i| p.sol.hill_sat[i]).sum();
            let mut shed: Vec<f64> = js.iter().map(|&i| p.shed[p.block[i] as usize]).collect();
            shed.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let pct = |k: f64, n: usize| 100.0 * k / n.max(1) as f64;
            lines.push(format!(
                "[hill:{tag}]   {name}: {} land cells, shed share median {:.4} | the rule applies to {} ({:.1} %) | over the rule's cells: median N/T {:.2e} /m, median (rho_r/rho_s) E/K {:.2e} /m, median relief over S_c L (R*) {:.2} | N/T >= (rho_r/rho_s) E/K (the linear criterion) in {:.2} %, the foot saturated (N L/T > S(L)) in {:.2} %, the whole hillslope (N L^2/2T >= R) in {:.2} % | AT THE GROUND in the solver: {:.1} % of the class, {:.1} % of the rule's cells",
                js.len(),
                ground::quantile(&shed, 0.5),
                rule.len(),
                pct(rule.len() as f64, js.len()),
                ground::quantile(&r_nt, 0.5),
                ground::quantile(&r_ed, 0.5),
                ground::quantile(&r_ss, 0.5),
                pct(lin as f64, rule.len()),
                pct(foot as f64, rule.len()),
                pct(whole as f64, rule.len()),
                pct(sat_class, js.len()),
                pct(sat_rule, rule.len())
            ));
        }
    }
    lines
}

/// The hook `shadow_hook` calls (see the block's head): at each asked epoch the three maps, the rule off and on, through the realm's own `ground_pass_with`; and the dump.
pub(super) fn hillslope_hook(r: &Realm, t: usize, height: &[i16]) {
    HILL.with(|cell| {
        let mut guard = cell.borrow_mut();
        let Some(run) = guard.as_mut() else { return };
        if !run.epochs.contains(&t) {
            return;
        }
        let mut lines: Vec<String> = Vec::new();
        let arms = hill_arms(r, t, height);
        let picked = springs_laws(&r.set.ground).remove(0).1;
        let h0 = ground::Hillslope::default();
        let on_set = ground::Set { hillslope: Some(h0), ..picked.clone() };
        let sky = ["humid", "arid", "mild"][r.sky_index(t)];
        lines.push(format!("[hill] ===== epoch {t} ({sky} sky), N = {} km: the picked laws (mantle on, Weibull by sky), the rule off and on =====", r.set.grid_n));
        lines.push(format!("[hill] benchmarks: {HILL_BENCH}"));
        // the check of the rule's shed threshold: the lava's age against the share its bare surface sheds (Jefferson et al. 2010: no surface drainage on lava 17 ka old, extensive networks by 1 Ma)
        let mut chk = String::new();
        for age in [1.0e4, 1.7e4, 1.0e5, 5.0e5, 1.0e6, 2.0e6, 1.0e7] {
            let rock = Rock { lith: Lith::Basalt, age_yr: age, th_m: 100.0, porosity: 0.1 };
            let sh = picked.runoff_share_in(r.sky_index(t), picked.surface_k_m_yr(&rock, r.gravity));
            chk.push_str(&format!(" {:.1e} yr: sheds {:.2e} ({});", age, sh, if h0.applies(sh) { "rule applies" } else { "no drain" }));
        }
        lines.push(format!("[hill] the lava's age against the share its bare surface sheds, mild sky of this epoch:{chk}"));
        let net = r.runoff_of(0, t);
        let mut dump_arm: Option<Pass> = None;
        for (arm, map) in &arms {
            for (tag, set, hill) in [("off", &picked, None), ("on", &on_set, Some(&h0))] {
                let clock = Instant::now();
                let pass = r.ground_pass_with(set, t, map, false, None);
                let secs = clock.elapsed().as_secs_f64();
                let e_cell = if hill.is_some() { r.hillslope_cells(set, t, &pass.z, &pass.block, &pass.shed) } else { Vec::new() };
                let tg = format!("t{t} {arm} {tag}");
                lines.extend(hill_pass_lines(&tg, &pass, &e_cell, hill, secs));
                if let Some(h) = hill {
                    lines.extend(hill_class_lines(&tg, &pass, &e_cell, h));
                }
                if *arm == "R" && tag == "off" {
                    dump_arm = Some(pass);
                }
            }
        }
        // the dump: the picked passes' inputs and each column's erosion rate, for `hillslope_replay_the_dumped_passes`
        if let Some(p) = dump_arm {
            let f = |a: &[f64]| a.iter().map(|x| format!("{x:e}")).collect::<Vec<_>>().join(" ");
            let col_land: Vec<bool> = r.cols.iter().map(|c| height[c.cell] > 0).collect();
            let mut o = String::new();
            o.push_str(&format!("net {:e}\ndelta {:e}\n", net, p.delta));
            o.push_str(&format!("block {}\n", p.block.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ")));
            o.push_str(&format!("shed {}\n", f(&p.shed)));
            o.push_str(&format!("top {}\n", p.top.iter().map(|&l| lith_code(l).to_string()).collect::<Vec<_>>().join(" ")));
            o.push_str(&format!("colland {}\n", col_land.iter().map(|&b| u8::from(b).to_string()).collect::<Vec<_>>().join(" ")));
            o.push_str(&format!("ecol {}\n", f(&(0..r.cols.len()).map(|c| r.hillslope_e_m_yr(c, t)).collect::<Vec<_>>())));
            for pr in &p.profs {
                let (d, i, j, w) = pr.tables();
                o.push_str(&format!("profile {}|{}|{}|{}\n", f(d), f(i), f(j), f(w)));
            }
            for (arm, map) in &arms {
                o.push_str(&format!("map {arm} {}\n", map.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ")));
            }
            let _ = std::fs::create_dir_all(&run.dir);
            let _ = std::fs::write(format!("{}/hill-t{t}.txt", run.dir), o);
        }
        for l in lines {
            eprintln!("{l}");
            run.out.push_str(&l);
            run.out.push('\n');
        }
    });
}

#[test]
#[ignore = "N=8 seed 22 (N by env): ONE play (ground water on, ONE WATER off, mantle off) and at the epochs HILL_EPOCHS (default 23) the three maps with THE HILLSLOPE INSIDE THE CELL off and on under the picked laws; writes target/planet-cache/hillslope-n8.txt (N in its name) and the dump HILL_DUMP (default target/planet-cache/hillslope-dump-n8)"]
fn n8_seed_22_hillslope_on_the_springs_maps() {
    let _g = heavy();
    let n = std::env::var("N").ok().and_then(|v| v.parse::<i32>().ok()).unwrap_or(8);
    let epochs: Vec<usize> = std::env::var("HILL_EPOCHS").ok().map(|v| v.split(',').filter_map(|x| x.trim().parse().ok()).collect()).unwrap_or_else(|| vec![EPOCHS - 1]);
    let dir = std::env::var("HILL_DUMP").unwrap_or_else(|_| "target/planet-cache/hillslope-dump-n8".to_string());
    HILL.with(|c| *c.borrow_mut() = Some(HillRun { epochs: epochs.clone(), dir, out: String::new() }));
    // (11-28: the water is the default; this play is the one whose ground water is on and whose ONE WATER, mantle and storm by sky are off, so those arms are put by hand: `first_water_n`)
    let (_real, secs) = played(22, &first_water_n(n));
    let text = HILL.with(|c| c.borrow_mut().take()).expect("the hillslope run was installed").out;
    let head = format!("[hill] seed 22 N={n}: ONE play of the history (ground water on, ONE WATER off, mantle off), {secs:.0} s wall; the arms were run at epochs {epochs:?} on that play's own stacks and sky\n");
    let _ = std::fs::write(format!("target/planet-cache/hillslope-n{n}.txt"), format!("{head}{text}"));
    assert!(!text.is_empty(), "the hook ran at the asked epochs");
}

/// One pass of a dumped record on one of its maps, the rule off (`hill` None) or on: the realm's own arithmetic (`ground_pass_with`: the recharge of a land cell is the net water
/// less its column's shed share; a cell takes its block's column's erosion rate where its surface sheds at least `min_shed`), the same solver.
fn hill_solve_dump(d: &SpringsDump, ecol: &[f64], map: &[i16], hill: Option<&ground::Hillslope>, nu: &ground::Numerics) -> (Pass, f64, Vec<f64>) {
    let z: Vec<f64> = map.iter().map(|&v| f64::from(v)).collect();
    let rech: Vec<f64> = (0..N).map(|c| if z[c] > 0.0 { d.net * (1.0 - d.shed[d.block[c] as usize]) } else { 0.0 }).collect();
    let e_cell: Vec<f64> = match hill {
        Some(h) => (0..N).map(|c| if z[c] > 0.0 && h.applies(d.shed[d.block[c] as usize]) { ecol[d.block[c] as usize] } else { f64::NAN }).collect(),
        None => Vec::new(),
    };
    let drains = hill.map(|h| h.drains(&z, &e_cell));
    let grid = ground::Grid { w: W as usize, h: H as usize, dx_m: 1000.0, z_m: &z, block: &d.block, recharge_m_yr: &rech };
    let clock = Instant::now();
    let sol = ground::solve_with(&grid, &d.profs, d.delta, nu, None, drains.as_ref());
    let secs = clock.elapsed().as_secs_f64();
    (Pass { net: d.net, z, block: d.block.clone(), profs: d.profs.clone(), k_inf: Vec::new(), shed: d.shed.clone(), delta: d.delta, sol, top: d.top.clone() }, secs, e_cell)
}

fn hill_read_ecol(path: &str) -> Vec<f64> {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let line = text.lines().find(|l| l.starts_with("ecol ")).expect("an ecol line");
    line["ecol ".len()..].split_whitespace().map(|x| x.parse::<f64>().expect("a number")).collect()
}

/// The variants of the sensitivity, one input moved at a time from the default; the first two are the LINEAR forms (the same law with `S_c` infinite; the design's first form,
/// density ratio 1 and K 0.01), the diffusivities of the lifeless range (1e-5, 1e-4, 3e-3) and of Earth with life (5e-3, 3e-2: for comparison only).
fn hill_variants(base: ground::Hillslope) -> Vec<(String, ground::Hillslope)> {
    let inf = f64::INFINITY;
    vec![
        ("LINEAR creep, same K and rho (S_c infinite)".to_string(), ground::Hillslope { critical_gradient: inf, ..base }),
        ("LINEAR creep, the design's first form: rho 1, K 0.01 m2/yr".to_string(), ground::Hillslope { critical_gradient: inf, density_ratio: 1.0, diffusivity_m2_yr: 0.01, ..base }),
        ("K 1e-5 m2/yr (lifeless: Dry Valleys low)".to_string(), ground::Hillslope { diffusivity_m2_yr: 1.0e-5, ..base }),
        ("K 1e-4 m2/yr (lifeless: Dry Valleys high)".to_string(), ground::Hillslope { diffusivity_m2_yr: 1.0e-4, ..base }),
        ("K 3e-3 m2/yr (lifeless: the arid unvegetated high)".to_string(), ground::Hillslope { diffusivity_m2_yr: 3.0e-3, ..base }),
        ("K 5e-3 m2/yr (Earth with life, for comparison)".to_string(), ground::Hillslope { diffusivity_m2_yr: 5.0e-3, ..base }),
        ("K 3e-2 m2/yr (Earth with life, for comparison)".to_string(), ground::Hillslope { diffusivity_m2_yr: 3.0e-2, ..base }),
        ("S_c 0.8 (vegetated Earth's low)".to_string(), ground::Hillslope { critical_gradient: 0.8, ..base }),
        ("L 30 m".to_string(), ground::Hillslope { length_m: 30.0, ..base }),
        ("L 160 m".to_string(), ground::Hillslope { length_m: 160.0, ..base }),
        ("rho_r/rho_s 1.5".to_string(), ground::Hillslope { density_ratio: 1.5, ..base }),
        ("min shed 0.1".to_string(), ground::Hillslope { min_shed: 0.1, ..base }),
    ]
}

#[test]
#[ignore = "the dumped passes of the hillslope test (HILL_DUMP, default target/planet-cache/hillslope-dump-n8) solved again: each epoch HILL_EPOCHS (default 8,16,23) on the three maps off and on, then at the present the sensitivities one at a time (HILL_SENS=0 skips them; HILL_ARMS=R,O,P); writes target/planet-cache/hillslope-replay[-<HILL_TAG>].txt"]
fn hillslope_replay_the_dumped_passes() {
    let dir = std::env::var("HILL_DUMP").unwrap_or_else(|_| "target/planet-cache/hillslope-dump-n8".to_string());
    let epochs: Vec<usize> = std::env::var("HILL_EPOCHS").ok().map(|v| v.split(',').filter_map(|x| x.trim().parse().ok()).collect()).unwrap_or_else(|| vec![8, 16, EPOCHS - 1]);
    let sens = std::env::var("HILL_SENS").map_or(true, |v| v != "0");
    let arms_only: Option<Vec<String>> = std::env::var("HILL_ARMS").ok().map(|v| v.split(',').map(|x| x.trim().to_string()).collect());
    let mut out = String::new();
    let mut line = |s: String| {
        eprintln!("{s}");
        out.push_str(&s);
        out.push('\n');
    };
    let nu = ground::Numerics::default();
    let base = ground::Hillslope::default();
    line(format!("[hill] benchmarks: {HILL_BENCH}"));
    line(format!("[hill] default law: L {} m, K {:.1e} m2/yr, S_c {}, rho_r/rho_s {}, min shed {}", base.length_m, base.diffusivity_m2_yr, base.critical_gradient, base.density_ratio, base.min_shed));
    for &t in &epochs {
        let path = format!("{dir}/hill-t{t}.txt");
        if !std::path::Path::new(&path).exists() {
            continue;
        }
        let d = springs_read(&path);
        let ecol = hill_read_ecol(&path);
        line(format!("[hill] ===== replay, epoch {t}: net water {:.3} m/yr =====", d.net));
        // the erosion rate the rule reads (the realm's relief law at the epoch's end, per land column) and what it makes of the hillslope at the default law, and as the linear form has it
        let mut e_land: Vec<f64> = (0..ecol.len()).filter(|&c| d.colland[c] && ecol[c].is_finite()).map(|c| ecol[c] * 1.0e6).collect();
        e_land.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let lin = ground::Hillslope { critical_gradient: f64::INFINITY, ..base };
        let non: Vec<f64> = e_land.iter().map(|&e| base.relief_m(e * 1.0e-6)).collect();
        let lr: Vec<f64> = e_land.iter().map(|&e| lin.relief_m(e * 1.0e-6)).collect();
        let es: Vec<f64> = e_land.iter().map(|&e| base.e_star(e * 1.0e-6)).collect();
        line(format!(
            "[hill] the erosion rate E of the {} land columns, m/Myr: p10 {:.1} p25 {:.1} p50 {:.1} p75 {:.1} p90 {:.1} max {:.1} (the relief law's E0 is 10) | E* = 2 E rho L / (K S_c): p25 {:.1} p50 {:.1} p75 {:.1} | hillslope relief m: Roering's law p25 {:.1} p50 {:.1} p75 {:.1} p90 {:.1} (never over S_c L = {:.1}); the linear form (relief rho E L^2 / 2K) p25 {:.0} p50 {:.0} p75 {:.0}",
            e_land.len(),
            ground::quantile(&e_land, 0.1),
            ground::quantile(&e_land, 0.25),
            ground::quantile(&e_land, 0.5),
            ground::quantile(&e_land, 0.75),
            ground::quantile(&e_land, 0.9),
            e_land.last().copied().unwrap_or(f64::NAN),
            ground::quantile(&es, 0.25),
            ground::quantile(&es, 0.5),
            ground::quantile(&es, 0.75),
            ground::quantile(&non, 0.25),
            ground::quantile(&non, 0.5),
            ground::quantile(&non, 0.75),
            ground::quantile(&non, 0.9),
            base.critical_gradient * base.length_m,
            ground::quantile(&lr, 0.25),
            ground::quantile(&lr, 0.5),
            ground::quantile(&lr, 0.75)
        ));
        for (arm, map) in &d.maps {
            if arms_only.as_ref().is_some_and(|a| !a.iter().any(|x| x == arm)) {
                continue;
            }
            let (p0, s0, _) = hill_solve_dump(&d, &ecol, map, None, &nu);
            for l in hill_pass_lines(&format!("t{t} {arm} off"), &p0, &[], None, s0) {
                line(l);
            }
            let (p1, s1, e1) = hill_solve_dump(&d, &ecol, map, Some(&base), &nu);
            for l in hill_pass_lines(&format!("t{t} {arm} on"), &p1, &e1, Some(&base), s1).into_iter().chain(hill_class_lines(&format!("t{t} {arm} on"), &p1, &e1, &base)) {
                line(l);
            }
            if sens && t == EPOCHS - 1 {
                for (name, h) in hill_variants(base) {
                    let (p, s, e) = hill_solve_dump(&d, &ecol, map, Some(&h), &nu);
                    line(hill_summary_line(&format!("t{t} {arm} on, {name}"), &p, &e, Some(&h), s));
                }
            }
        }
    }
    let _ = std::fs::write(format!("target/planet-cache/hillslope-replay{}.txt", std::env::var("HILL_TAG").map_or(String::new(), |t| format!("-{t}"))), out);
}

#[test]
#[ignore = "N=32 seed 22: the whole realm played with THE HILLSLOPE INSIDE THE CELL on (and again with ONE WATER on): the book is exact, every pass closes, the table is under the ground; printed against the same realm with the rule off"]
fn n32_the_realm_played_with_the_hillslope_rule_on_keeps_the_book_and_closes_every_pass() {
    let _g = heavy();
    // (11-28: the water is the default; this test's arms are the ground water alone (ONE WATER, mantle and storm by sky off) and then ONE WATER on that same ground, so both are put by hand: `first_water_n`)
    let (off, secs_off) = played(22, &first_water_n(32));
    let mut on_set = first_water_n(32);
    on_set.ground.hillslope = Some(ground::Hillslope::default());
    let (on, secs_on) = played(22, &on_set);
    check_water(&on);
    println!("[hill:n32] seed 22 N=32: rule off {secs_off:.0} s, on {secs_on:.0} s (the passes' own seconds: off {:.2}, on {:.2})", off.water_secs.iter().sum::<f64>(), on.water_secs.iter().sum::<f64>());
    for (t, (a, b)) in off.rows.iter().zip(on.rows.iter()).enumerate() {
        let (wa, wb) = (&a.water, &b.water);
        println!(
            "[hill:n32] t{t:2} {:5} land {:5} | springs off {:4} on {:4} | depth p50 off {:6.1} on {:6.1} m, p90 off {:6.1} on {:6.1} | BFI off {:.2} on {:.2} | imbalance on {:+.1e} | {} rounds converged {} | pores' water change on {:+.3e} mol (off {:+.3e})",
            a.sky, wa.land_cells, wa.spring_cells, wb.spring_cells, wa.depth_p50_m, wb.depth_p50_m, wa.depth_p90_m, wb.depth_p90_m, wa.bfi, wb.bfi, wb.imbalance, wb.outer, wb.converged, wb.stock_change_mol as f64, wa.stock_change_mol as f64
        );
    }
    // ONE WATER too: the start pass reads the streams' water of every cell (`q_cell`), the drains' included
    let mut ow_base = first_water_n(32);
    ow_base.one_water = true;
    let mut ow_set = ow_base.clone();
    ow_set.ground.hillslope = Some(ground::Hillslope::default());
    let (ow, secs_ow) = played(22, &ow_set);
    check_water(&ow);
    let (ow_off, _) = played(22, &ow_base);
    println!("[hill:n32] with ONE WATER on ({secs_ow:.0} s): the streams' runoff of the cells, mean q_s / net over the land cells, off then on, by epoch:");
    for (t, (a, b)) in ow_off.rows.iter().zip(ow.rows.iter()).enumerate() {
        println!("[hill:n32]   t{t:2} cell_q_net_mean off {:.3} on {:.3} | column mean off {:.3} on {:.3} | factor off {:.3} on {:.3}", a.one_water.cell_q_net_mean, b.one_water.cell_q_net_mean, a.one_water.q_net_mean, b.one_water.q_net_mean, a.one_water.factor_mean, b.one_water.factor_mean);
    }
}

// ===========================================================================
// WHAT MOVES IF THE HILLSLOPE RULE WERE A DEFAULT (the lead's question of 11-28): ONE realm (seed 22, N=8) played twice under the defaults, the rule off and on
// ===========================================================================
//
// `Settings::default()` at N=8 in both arms (the ground water, the mantle, the storm by sky and ONE WATER all on, as they are since 11-28); the only difference is
// `ground.hillslope`: None (the default) and `Some(ground::Hillslope::default())`. Every epoch's rows are printed off -> on with the change in percent; nothing is asserted
// against a benchmark and nothing is tuned (the checks come after the numbers are written: a two-hour play is not lost to an assertion).

/// The median of a list (NaN where it is empty).
fn hill_median(mut v: Vec<f64>) -> f64 {
    v.retain(|x| x.is_finite());
    if v.is_empty() {
        return f64::NAN;
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v[v.len() / 2]
}

/// The present's land columns by the class of the rock the rain meets (the first of `ground_rocks`, as the pass's own `top`): the columns, the median depth of the table under
/// the ground, m, the share of them at the ground, and the median depth of those that hold cave levels and of those that hold lava tubes.
fn hill_present_by_class(r: &Realm) -> Vec<String> {
    let t = EPOCHS - 1;
    let mut out = Vec::new();
    let (mut depth, mut at, mut n) = (vec![Vec::new(); 5], [0u32; 5], [0u32; 5]);
    let (mut d_caves, mut d_tubes) = (Vec::new(), Vec::new());
    for c in 0..r.cols.len() {
        let Some(w) = r.water_of(t, c) else { continue };
        if !(w.z_m > 0.0) {
            continue;
        }
        let k = class_of(r.ground_rocks(c, t).first().map_or(Lith::Crystalline, |x| x.lith));
        n[k] += 1;
        at[k] += u32::from(w.spring);
        depth[k].push(w.depth_m);
        if !r.cols[c].caves.is_empty() {
            d_caves.push(w.depth_m);
        }
        if !r.cols[c].tubes.is_empty() {
            d_tubes.push(w.depth_m);
        }
    }
    for k in 0..5 {
        out.push(format!("  {:11} land columns {:4}, at the ground {:4} ({:5.1} %), depth of the table: median {:7.2} m", CLASS_NAMES[k], n[k], at[k], 100.0 * f64::from(at[k]) / f64::from(n[k].max(1)), hill_median(depth[k].clone())));
    }
    out.push(format!("  columns with cave levels {:4}: median depth of the table {:7.2} m", d_caves.len(), hill_median(d_caves)));
    out.push(format!("  columns with lava tubes  {:4}: median depth of the table {:7.2} m", d_tubes.len(), hill_median(d_tubes)));
    out
}

#[test]
#[ignore = "N=8 seed 22 under the defaults, the hillslope rule off and on (two full plays): writes target/planet-cache/hillslope-n8.txt"]
fn n8_seed_22_the_hillslope_rule_off_and_on() {
    let _g = heavy();
    let c0 = cpu_secs();
    // (11-28: the rule is a default now, so the off arm takes it out by hand; the scan measures the same two arms as before)
    let mut off_set = Settings { grid_n: 8, ..Settings::default() };
    off_set.ground.hillslope = None;
    let (a, sa) = played(22, &off_set);
    let c1 = cpu_secs();
    let mut on_set = off_set.clone();
    on_set.ground.hillslope = Some(ground::Hillslope::default());
    let (b, sb) = played(22, &on_set);
    let c2 = cpu_secs();
    let mut s = String::new();
    let mut line = |t: String| {
        s.push_str(&t);
        s.push('\n');
    };
    let rel = |x: f64, y: f64| if x.abs() > 0.0 { 100.0 * (y - x) / x.abs() } else { f64::NAN };
    let load = std::fs::read_to_string("/proc/loadavg").unwrap_or_default();
    line(format!(
        "[hill:n8] seed 22 N=8, the defaults, the hillslope rule (`ground.hillslope`) off then on, the same realm otherwise: off {sa:.0} s wall {:.0} CPU-s; on {sb:.0} s wall {:.0} CPU-s (budget 6760 x 1.35 = 9126); load average at the end {}",
        c1 - c0,
        c2 - c1,
        load.trim()
    ));
    line(format!(
        "[hill:n8] the rule on: {:?}; ONE WATER {} in both, mantle {}, storm by sky {}",
        on_set.ground.hillslope.as_ref().unwrap(),
        on_set.one_water,
        on_set.ground.mantle,
        on_set.ground.storm_by_sky.is_some()
    ));
    line("[hill:n8] EVERY EPOCH, off -> on (percent change in brackets; for a share, the change in points as well):".to_string());
    let (mut sum_exh, mut sum_exh_off, mut sum_co2, mut sum_co2_off, mut sum_carb, mut sum_carb_off) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for t in 0..EPOCHS {
        let (x, y) = (&a.rows[t], &b.rows[t]);
        let (wx, wy) = (&x.water, &y.water);
        let share = |w: &ground::WaterRow| 100.0 * f64::from(w.spring_cells) / f64::from(w.land_cells.max(1));
        let within = |w: &ground::WaterRow, k: usize| w.fan_bins[..k].iter().sum::<f64>();
        let over = |w: &ground::WaterRow| if w.net_mean_m_yr > 0.0 { 100.0 * w.runoff_mean_m_yr / w.net_mean_m_yr } else { f64::NAN };
        line(format!(
            "[hill:n8] t{t:2} {:5} LAND columns {:3} -> {:3} ({:+.1} %), land cells {:5} -> {:5} ({:+.1} %)",
            x.sky,
            x.land_cols,
            y.land_cols,
            rel(f64::from(x.land_cols), f64::from(y.land_cols)),
            wx.land_cells,
            wy.land_cells,
            rel(f64::from(wx.land_cells), f64::from(wy.land_cells))
        ));
        line(format!(
            "[hill:n8] t{t:2}       GROUND WATER: at the ground {:.2} -> {:.2} % of the land ({:+.2} points, {:+.1} %) | depth median {:.2} -> {:.2} m ({:+.1} %), mean {:.2} -> {:.2} m | within 5 m {:.2} -> {:.2} % ({:+.2} points, {:+.1} %), within 10 m {:.2} -> {:.2} % ({:+.2} points, {:+.1} %) | baseflow index {:.4} -> {:.4} ({:+.1} %) | overland runoff / net water {:.2} -> {:.2} % ({:+.1} %), recharge {:.4} -> {:.4} m/yr | imbalance {:+.1e} -> {:+.1e}, {} -> {} rounds, converged {} -> {}",
            share(wx),
            share(wy),
            share(wy) - share(wx),
            rel(share(wx), share(wy)),
            wx.depth_p50_m,
            wy.depth_p50_m,
            rel(wx.depth_p50_m, wy.depth_p50_m),
            wx.depth_mean_m,
            wy.depth_mean_m,
            within(wx, 6),
            within(wy, 6),
            within(wy, 6) - within(wx, 6),
            rel(within(wx, 6), within(wy, 6)),
            within(wx, 7),
            within(wy, 7),
            within(wy, 7) - within(wx, 7),
            rel(within(wx, 7), within(wy, 7)),
            wx.bfi,
            wy.bfi,
            rel(wx.bfi, wy.bfi),
            over(wx),
            over(wy),
            rel(over(wx), over(wy)),
            wx.recharge_mean_m_yr,
            wy.recharge_mean_m_yr,
            wx.imbalance,
            wy.imbalance,
            wx.outer,
            wy.outer,
            wx.converged,
            wy.converged
        ));
        line(format!(
            "[hill:n8] t{t:2}       ONE WATER: E mean at the start {:.2} -> {:.2} m/Myr ({:+.1} %), at the end {:.2} -> {:.2} m/Myr ({:+.1} %), denudation mean {:.2} -> {:.2} m/Myr ({:+.1} %) | exhumed {:.1} -> {:.1} m ({:+.1} %) | streams' water q_s/net, columns {:.4} -> {:.4}, cells {:.4} -> {:.4}, relief-law factor {:.4} -> {:.4}",
            x.e_start_mean_m_myr,
            y.e_start_mean_m_myr,
            rel(x.e_start_mean_m_myr, y.e_start_mean_m_myr),
            x.e_end_mean_m_myr,
            y.e_end_mean_m_myr,
            rel(x.e_end_mean_m_myr, y.e_end_mean_m_myr),
            x.denudation_mean_m_myr,
            y.denudation_mean_m_myr,
            rel(x.denudation_mean_m_myr, y.denudation_mean_m_myr),
            x.exhumed_m,
            y.exhumed_m,
            rel(x.exhumed_m, y.exhumed_m),
            x.one_water.q_net_mean,
            y.one_water.q_net_mean,
            x.one_water.cell_q_net_mean,
            y.one_water.cell_q_net_mean,
            x.one_water.factor_mean,
            y.one_water.factor_mean
        ));
        line(format!(
            "[hill:n8] t{t:2}       AIR AND SEA: CO2 consumed {:.4e} -> {:.4e} mol ({:+.2} %) | T end {:.3} -> {:.3} K ({:+.3} K) | pCO2 end {:.2} -> {:.2} ppm ({:+.2} %) | carbonate laid {:.4e} -> {:.4e} mol ({:+.2} %)",
            x.co2_consumed_mol as f64,
            y.co2_consumed_mol as f64,
            rel(x.co2_consumed_mol as f64, y.co2_consumed_mol as f64),
            x.t_k_end,
            y.t_k_end,
            y.t_k_end - x.t_k_end,
            x.p_co2_ppm_end,
            y.p_co2_ppm_end,
            rel(x.p_co2_ppm_end, y.p_co2_ppm_end),
            x.carbonate_mol as f64,
            y.carbonate_mol as f64,
            rel(x.carbonate_mol as f64, y.carbonate_mol as f64)
        ));
        sum_exh_off += x.exhumed_m;
        sum_exh += y.exhumed_m;
        sum_co2_off += x.co2_consumed_mol as f64;
        sum_co2 += y.co2_consumed_mol as f64;
        sum_carb_off += x.carbonate_mol as f64;
        sum_carb += y.carbonate_mol as f64;
    }
    line(format!(
        "[hill:n8] WHOLE HISTORY: exhumed {sum_exh_off:.4e} -> {sum_exh:.4e} m ({:+.2} %), CO2 consumed {sum_co2_off:.4e} -> {sum_co2:.4e} mol ({:+.2} %), carbonate laid {sum_carb_off:.4e} -> {sum_carb:.4e} mol ({:+.2} %)",
        rel(sum_exh_off, sum_exh),
        rel(sum_co2_off, sum_co2),
        rel(sum_carb_off, sum_carb)
    ));
    line("[hill:n8] THE PRESENT (the end of the last epoch), off then on:".to_string());
    let (ka, kb, ta, tb) = (a.karst_report(), b.karst_report(), a.tube_report(), b.tube_report());
    let pct = |x: f64, y: f64| format!("{x:.2} -> {y:.2} ({:+.1} %)", rel(x, y));
    line(format!(
        "[hill:n8] CAVES (`karst_report`): land columns {} -> {}; limestone columns {} -> {}; columns with passages {} -> {}; passages (levels) {} -> {} ({:+.1} %); dry {} -> {}; at the table {} -> {}; flooded {} -> {} | dry share {:.1} -> {:.1} % | deepest dry passage {:.1} -> {:.1} m under its surface; lowest dry floor {:.1} -> {:.1} m over the sea",
        ka.land_cols,
        kb.land_cols,
        ka.limestone_cols,
        kb.limestone_cols,
        ka.cave_cols,
        kb.cave_cols,
        ka.levels,
        kb.levels,
        rel(f64::from(ka.levels), f64::from(kb.levels)),
        ka.dry,
        kb.dry,
        ka.water_table,
        kb.water_table,
        ka.flooded,
        kb.flooded,
        100.0 * f64::from(ka.dry) / f64::from(ka.levels.max(1)),
        100.0 * f64::from(kb.dry) / f64::from(kb.levels.max(1)),
        ka.deepest_dry_m,
        kb.deepest_dry_m,
        ka.lowest_dry_z_m,
        kb.lowest_dry_z_m
    ));
    line(format!(
        "[hill:n8] TUBES (`tube_report`): columns with tubes {} -> {}; count {}; dry {}; partly {}; flooded {}; made {}; filled {}; unroofed {}; length {} km; dry {} km; flooded {} km",
        ta.cave_cols,
        tb.cave_cols,
        pct(ta.count, tb.count),
        pct(ta.dry, tb.dry),
        pct(ta.partly, tb.partly),
        pct(ta.flooded, tb.flooded),
        pct(ta.made, tb.made),
        pct(ta.filled, tb.filled),
        pct(ta.unroofed, tb.unroofed),
        pct(ta.length_km, tb.length_km),
        pct(ta.dry_km, tb.dry_km),
        pct(ta.flooded_km, tb.flooded_km)
    ));
    for (tag, r) in [("off", &a), ("on", &b)] {
        line(format!("[hill:n8] THE TABLE AT THE PRESENT's land columns by the class of the rock the rain meets, rule {tag}:"));
        for l in hill_present_by_class(r) {
            line(format!("[hill:n8] {l}"));
        }
    }
    let books = |r: &Realm| (0..EPOCHS).filter(|&t| !r.rows[t].book_ok).collect::<Vec<_>>();
    let closed = |r: &Realm| (0..EPOCHS).filter(|&t| !r.rows[t].water.converged || !(r.rows[t].water.imbalance.abs() < 1.0e-6)).collect::<Vec<_>>();
    let worst = |r: &Realm| r.rows.iter().map(|x| x.water.imbalance.abs()).fold(0.0, f64::max);
    for (tag, r) in [("off", &a), ("on", &b)] {
        line(format!(
            "[hill:n8] {tag}: the book exact in {} of {EPOCHS} epochs (broken at {:?}); every ground-water pass closed in {} of {EPOCHS} epochs (not at {:?}), worst imbalance {:.2e}; the passes took {:.1} s in all",
            EPOCHS - books(r).len(),
            books(r),
            EPOCHS - closed(r).len(),
            closed(r),
            worst(r),
            r.water_secs.iter().sum::<f64>()
        ));
    }
    print!("{s}");
    let _ = std::fs::write("target/planet-cache/hillslope-n8.txt", &s);
    // (the checks come after the numbers are written)
    check_water(&a);
    check_water(&b);
}

// ---------------------------------------------------------------------------
// THE ROCK'S WATER IN THE CAVES AND THE TUBES (`Settings::rock_water`, `realm_drip.rs`, `Realm::drips`)
// ---------------------------------------------------------------------------
//
// The switch reads the finished realm: the play is the same whatever it says (the rows, the beds and the book), and `drips` makes the water that falls into every dry tube and
// dry cave of the present, with the old column (switch off) or the cured one (on). The scans print against the springs and the karst drips the speleo tests carry; nothing here
// asserts a hit or a miss against a measurement.
//
// Run (one thread, a private mount namespace so nothing writes into the shared dirs; see target/experiments/wire/run.sh):
//   <test binary> world::chem::realm::ground_water::tests::rock_water::<name> --ignored --exact --nocapture --test-threads=1

mod rock_water {
    use super::*;
    use crate::world::chem::phase::atomic_weight;
    use crate::world::chem::realm::drip::{DripKind, DripSite};
    use crate::world::chem::speleo::{self, Kind as SKind};

    fn mw(e: El) -> f64 {
        atomic_weight(e).unwrap()
    }

    /// A spring of the notes, mg/L (`rock-water-access.md` C1: Caldwell 1998, USGS WRIR 97-4233, Appendix 3 p. 38 and Appendix 5 pp. 44-45 (1995 samples), the alkalinity as CaCO3 mg/L
    /// over 50 = meq/L; `glass-saturation.md` 4a: Gislason & Rettig 1986, USGS OFR 87-49 Table 3 (printed p. 12); the data as `speleo__tests`' `rockfront::cascade` and `iceland`).
    struct Spring {
        t_c: f64,
        ph: f64,
        sio2: f64,
        na: f64,
        k: f64,
        ca: f64,
        mg: f64,
        carb_mmol: f64,
    }

    impl Spring {
        fn mmol(&self) -> (f64, f64, f64, f64, f64) {
            (self.na / mw(El::Na), self.k / mw(El::K), self.ca / mw(El::Ca), self.mg / mw(El::Mg), self.sio2 / (mw(El::Si) + 2.0 * mw(El::O)))
        }
        fn load_meq(&self) -> f64 {
            let (na, k, ca, mg, _) = self.mmol();
            na + k + 2.0 * ca + 2.0 * mg
        }
    }

    fn cascade() -> Vec<Spring> {
        vec![
            Spring { t_c: 3.0, ph: 7.5, sio2: 27.0, na: 2.5, k: 1.2, ca: 2.6, mg: 0.97, carb_mmol: 0.30 },
            Spring { t_c: 4.5, ph: 7.2, sio2: 29.0, na: 4.3, k: 1.0, ca: 4.7, mg: 2.0, carb_mmol: 0.58 },
            Spring { t_c: 7.5, ph: 8.3, sio2: 34.0, na: 9.5, k: 1.3, ca: 5.1, mg: 3.6, carb_mmol: 0.96 },
        ]
    }

    fn iceland() -> Vec<Spring> {
        let co2 = mw(El::C) + 2.0 * mw(El::O);
        let row = |t_c, ph, sio2, na, ca, k, mg, c: f64| Spring { t_c, ph, sio2, na, k, ca, mg, carb_mmol: c / co2 };
        vec![
            row(4.4, 9.00, 18.1, 15.8, 4.35, 1.11, 2.44, 35.6),
            row(4.6, 9.15, 16.3, 14.4, 4.93, 1.01, 2.15, 30.0),
            row(4.4, 9.17, 16.9, 14.6, 5.07, 1.00, 2.15, 31.0),
            row(5.4, 9.26, 18.2, 17.4, 5.58, 0.92, 2.11, 32.7),
            row(4.9, 9.17, 17.4, 17.0, 6.48, 0.85, 2.78, 33.0),
            row(4.4, 9.10, 17.8, 19.2, 5.38, 0.91, 2.55, 39.6),
            row(2.0, 9.28, 14.8, 9.48, 3.30, 0.72, 1.98, 23.3),
            row(34.2, 10.23, 45.5, 37.3, 1.27, 0.95, 0.04, 23.6),
            row(3.1, 9.15, 15.0, 7.63, 3.52, 0.42, 1.70, 18.6),
            row(3.9, 9.18, 15.0, 8.00, 3.51, 0.41, 1.66, 19.8),
            row(3.9, 9.45, 16.0, 9.23, 3.46, 0.44, 1.50, 19.1),
            row(2.8, 9.20, 16.0, 8.48, 3.41, 0.54, 2.10, 23.9),
        ]
    }

    fn range(v: impl Iterator<Item = f64>) -> (f64, f64) {
        v.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| (lo.min(x), hi.max(x)))
    }

    /// The springs' ranges: pH, load meq/kg, carbonate, Na, K, Ca, Mg, SiO2 (mmol/kg).
    #[derive(Clone, Copy)]
    struct Ranges {
        ph: (f64, f64),
        load: (f64, f64),
        carb: (f64, f64),
        na: (f64, f64),
        k: (f64, f64),
        ca: (f64, f64),
        mg: (f64, f64),
        si: (f64, f64),
    }

    fn ranges_of(v: &[&Spring]) -> Ranges {
        Ranges {
            ph: range(v.iter().map(|x| x.ph)),
            load: range(v.iter().map(|x| x.load_meq())),
            carb: range(v.iter().map(|x| x.carb_mmol)),
            na: range(v.iter().map(|x| x.mmol().0)),
            k: range(v.iter().map(|x| x.mmol().1)),
            ca: range(v.iter().map(|x| x.mmol().2)),
            mg: range(v.iter().map(|x| x.mmol().3)),
            si: range(v.iter().map(|x| x.mmol().4)),
        }
    }

    /// The Cascade springs alone, and the springs under 10 C (the 3 Cascade and the cold NE Iceland rows: the ranges the speleo tests print).
    fn spring_ranges() -> (Ranges, Ranges) {
        let (c, i) = (cascade(), iceland());
        let casc: Vec<&Spring> = c.iter().collect();
        let all: Vec<&Spring> = c.iter().chain(i.iter().filter(|x| x.t_c < 10.0)).collect();
        (ranges_of(&casc), ranges_of(&all))
    }

    fn rg(r: (f64, f64), digits: usize) -> String {
        format!("{:.d$}-{:.d$}", r.0, r.1, d = digits)
    }

    /// A value against a range: IN, or how far under the lowest / over the highest (never asserted).
    fn verdict(x: f64, r: (f64, f64)) -> String {
        if !x.is_finite() {
            "n/a".to_string()
        } else if x < r.0 {
            format!("MISS low x{:.2} of the lowest", x / r.0)
        } else if x > r.1 {
            format!("MISS high x{:.2} of the highest", x / r.1)
        } else {
            "HIT".to_string()
        }
    }

    fn water_line(label: &str, x: f64, casc: (f64, f64), all: (f64, f64), digits: usize) -> String {
        format!("      {label:<22} {x:>9.digits$}   Cascade {} {}; under 10 C {} {}", rg(casc, digits), verdict(x, casc), rg(all, digits), verdict(x, all))
    }

    fn secs_of(s: &DripSite) -> String {
        format!("{:.1} s", s.secs)
    }

    /// What one site printed: its roof, its water against the springs (tubes) or the karst drips (caves), its speleothems and its book.
    fn site_text(s: &DripSite, casc: &Ranges, all: &Ranges) -> String {
        let mut t = String::new();
        let kind = match s.kind {
            DripKind::Tube => "TUBE",
            DripKind::Cave => "CAVE",
        };
        t.push_str(&format!(
            "  {kind} column {} at ({}, {}) host e{}#{} {} count {:.4}: roof {:.2} m of {}; host {:?} {:.3e} yr old, log10 k {:.2} (k {:.2e} m2); run {:.3e} yr at {:.2} K, air {:.1} ppm, recharge {:.4} m/yr, {} sites; switch {}: {} layers handed to the column, {}\n",
            s.col,
            s.at.0,
            s.at.1,
            s.host.0,
            s.host.1,
            s.state,
            s.count,
            s.roof_m,
            s.roof_beds.iter().map(|b| format!("{} {:.2} m", b.0.label(), b.1)).collect::<Vec<_>>().join(" + "),
            s.lith,
            s.age_yr,
            s.log_k,
            libm::pow(10.0, s.log_k),
            s.years,
            s.t_k,
            1.01325e6 * s.p_air_atm,
            s.recharge_m_yr,
            s.cave.sites.round(),
            if s.rock_water { "ON" } else { "off" },
            s.layers,
            secs_of(s)
        ));
        let o = match &s.outcome {
            Ok(o) => o,
            Err(e) => {
                t.push_str(&format!("      REFUSED: {e}\n"));
                return t;
            }
        };
        let (d, i) = (&o.drip, &o.drip.ions);
        let load = 1.0e3 * (i.na + i.k + 2.0 * i.ca + 2.0 * i.mg);
        let gas = &o.roof.gas;
        let p_bottom = if gas.on { gas.p_atm.last().copied().unwrap_or(f64::NAN) } else { f64::NAN };
        t.push_str(&format!(
            "      the roof's layers: {} (thickest {:.2} m, thinnest {:.3} m); the book {}; steps {}, solver unmet steps {}, pH bound steps {}, gas solves {} unmet {}\n",
            o.roof.layers,
            o.roof.thickness_m.iter().cloned().fold(0.0, f64::max),
            o.roof.thickness_m.iter().cloned().fold(f64::INFINITY, f64::min),
            if o.book_ok && o.tracer_ok { "exact" } else { "BROKEN" },
            o.roof.steps,
            o.roof.conv.unconverged_steps,
            o.roof.ph_bound_steps,
            o.roof.conv.gas_solves,
            o.roof.conv.gas_unmet
        ));
        t.push_str(&format!(
            "      the rock's CO2 at the bottom layer: {}; the water in the rock at pH {:.2} (first step) {:.2} (mean of the steps) {:.2} (last step), at the cave's air pH {:.2}; Ca/Mg/Na/K/SiO2 in mmol/kg (the run's mean exit water): {:.4} {:.4} {:.4} {:.4} {:.4}; load {:.4} meq/kg; carbon (the book's) {:.4}, dissolved in the rock at the first step {:.4} mmol/kg; SI calcite {:.2}\n",
            if p_bottom.is_finite() { format!("{:.2e} atm ({:.4} of the surface air's {:.2e} atm: the soil air the water meets at the top)", p_bottom, p_bottom / o.cave.p_soil_atm, o.cave.p_soil_atm) } else { "not modelled (the old column: open to the soil air above 2 m, closed below)".to_string() },
            o.roof.ph_first,
            o.roof.ph_mean,
            o.roof.ph_last,
            d.ph_air,
            1e3 * i.ca,
            1e3 * i.mg,
            1e3 * i.na,
            1e3 * i.k,
            1e3 * i.si,
            load,
            1e3 * d.dic,
            1e3 * o.roof.dic_rock_mol_kg,
            d.si_cal
        ));
        match s.kind {
            DripKind::Tube => {
                t.push_str("      against the cold springs (never asserted):\n");
                t.push_str(&format!("{}\n", water_line("pH in the rock, last step", o.roof.ph_last, casc.ph, all.ph, 2)));
                t.push_str(&format!("{}\n", water_line("load meq/kg (run mean)", load, casc.load, all.load, 3)));
                t.push_str(&format!("{}\n", water_line("carbon, run mean (book)", 1e3 * d.dic, casc.carb, all.carb, 3)));
                t.push_str(&format!("{}\n", water_line("DIC in the rock, 1st step", 1e3 * o.roof.dic_rock_mol_kg, casc.carb, all.carb, 3)));
                t.push_str(&format!("{}\n", water_line("Ca mmol/kg", 1e3 * i.ca, casc.ca, all.ca, 4)));
                t.push_str(&format!("{}\n", water_line("Mg mmol/kg", 1e3 * i.mg, casc.mg, all.mg, 4)));
                t.push_str(&format!("{}\n", water_line("Na mmol/kg", 1e3 * i.na, casc.na, all.na, 4)));
                t.push_str(&format!("{}\n", water_line("K mmol/kg", 1e3 * i.k, casc.k, all.k, 4)));
                t.push_str(&format!("{}\n", water_line("SiO2 mmol/kg", 1e3 * i.si, casc.si, all.si, 4)));
            }
            DripKind::Cave => {
                // the karst drip ranges the speleo tests carry (`benchmarks_against_their_sources_printed`): Wong et al. 2011's Texas drips, Mg/Ca 0.01-2.45; the growth of a stalagmite,
                // SISAL's 2e-5 to 1 mm/yr (Fohlmeister et al. 2020 Sec. 4.2), a soda straw's 0.09-0.92 mm/yr (Perrette & Jaillet 2010), cave calcite on a watch glass 4-108 um/yr (Wassenburg 2020 Sec. 5.3.1)
                t.push_str("      against the karst drips the speleo tests carry (never asserted):\n");
                t.push_str(&format!("{}\n", water_line("drip Mg/Ca mol/mol", i.ratios().0, (0.01, 2.45), (0.01, 2.45), 3)));
                if let Some(g) = o.of(SKind::Stalagmite) {
                    let mm = 10.0 * g.length_cm / g.age_yr;
                    t.push_str(&format!("{}\n", water_line("stalagmite mm/yr", mm, (2.0e-5, 1.0), (2.0e-5, 1.0), 5)));
                    t.push_str(&format!("{}\n", water_line("calcite um/yr (4-108)", 1.0e4 * g.length_cm / g.age_yr, (4.0, 108.0), (4.0, 108.0), 3)));
                }
                if let Some(g) = o.of(SKind::Stalactite) {
                    t.push_str(&format!("{}\n", water_line("straw mm/yr", 10.0 * g.length_cm / g.age_yr, (0.09, 0.92), (0.09, 0.92), 4)));
                }
            }
        }
        t.push_str(&format!("      the cave: T {:.2} K, soil air {:.1} ppm, cave air {:.1} ppm, room {:.0} cm; the excess over calcite in the cave's air {:.3e} mol/kg, laid: {}\n", s.t_k, 1.01325e6 * o.cave.p_soil_atm, 1.01325e6 * o.cave.p_air_atm, o.cave.height_cm, d.excess, o.laid));
        if o.speleothems.is_empty() {
            t.push_str("      speleothems: none\n");
        }
        for sp in &o.speleothems {
            let ph = |p: Phase| sp.layer.mol_of(p);
            t.push_str(&format!(
                "      speleothem {:?} x{} ({:.0} yr): calcite {} aragonite {} magnesite {} gypsum {} opal {} mol, {:.3} kg a site-class; length {:.3} cm, radius {:.3} cm, mineral {:?}\n",
                sp.kind,
                sp.count,
                sp.age_yr,
                ph(Phase::Calcite),
                ph(Phase::Aragonite),
                ph(Phase::Magnesite),
                ph(Phase::Gypsum),
                ph(Phase::Opal),
                sp.mass_kg(),
                sp.length_cm,
                sp.radius_cm,
                sp.mineral()
            ));
        }
        for n in &o.notes {
            t.push_str(&format!("      note: {n}\n"));
        }
        t
    }

    fn rw_n(n: i32, on: bool) -> Settings {
        let mut s = set_n(n);
        s.rock_water = on;
        s
    }

    /// The realm's own reports of its tubes and its caves, as the scans print them.
    fn reports(r: &Realm) -> String {
        let (tb, k) = (r.tube_report(), r.karst_report());
        let mut s = String::new();
        s.push_str(&format!(
            "  TUBES' REPORT: held at the present {:.4} (dry {:.4}, partly {:.4}, flooded {:.4}), {:.3} km ({:.3} km dry); made {:.2} filled {:.2} unroofed {:.2}; young (under {:.1} Myr) {:.4}; families {} in {} columns; the last epoch's land plume lava columns {}\n",
            tb.count, tb.dry, tb.partly, tb.flooded, tb.length_km, tb.dry_km, tb.made, tb.filled, tb.unroofed, tb.young_myr, tb.young, tb.families, tb.cave_cols, r.rows.last().map_or(0, |x| x.tubes.by_setting[0])
        ));
        s.push_str(&format!(
            "  CAVES' REPORT: limestone columns {} (thick {}, marble {}), columns with passages {}, passages held {} (flooded {}, at the table {}, dry {}); made {} failed stands {} unroofed {}; dissolved {:.3e} mol, speleothem {:.3e} mol ({:.3e} kg); young (under {:.1} Myr) {}, of them dry {}\n",
            k.limestone_cols, k.thick_cols, k.marble_cols, k.cave_cols, k.levels, k.flooded, k.water_table, k.dry, k.new_levels, k.failed_stands, k.destroyed, k.dissolved_mol as f64, k.speleothem_mol as f64, k.speleothem_kg, k.young_myr, k.young, k.young_dry
        ));
        s
    }

    /// The book of the play, every epoch and at the end.
    fn book_line(r: &Realm) -> String {
        let ok = r.rows.iter().all(|x| x.book_ok && x.karst.book_ok);
        let end = r.book().map_or(false, |b| b.same(&r.book0).is_ok());
        format!("the element book exact in all {} epochs: {}; the whole book against the first one at the end: {}", r.rows.len(), if ok { "yes" } else { "NO" }, if end { "exact" } else { "NOT EXACT" })
    }

    /// A text of every row, bed and the book of a play: two plays of one realm give the same text.
    fn play_digest(r: &Realm) -> (u64, u64, u64) {
        let rows: String = r.rows.iter().map(untimed_row).collect::<Vec<_>>().join("\n");
        let beds: String = r.cols.iter().map(|c| format!("{}:{}:{:?};", c.beds.len(), c.ground_mol, c.beds.last().map(|b| (b.kind.label(), b.born)))).collect();
        let book = format!("{:?}", r.book().expect("the book").el.iter().map(|x| *x as i64).collect::<Vec<_>>());
        (fnv(&rows), fnv(&beds), fnv(&book))
    }

    /// THE RIVER-BED PROBE (the task that made the realm keep the solver's bed): the digest of seed 22 at N=32 with the rivers on, to be run on the tree before the kept bed
    /// and on the tree after it, the two lines to be compared. It prints `play_digest`'s three numbers, the digest of the rows with each canyon written by its older
    /// fields only (a canyon row that has a newer field prints it in `{:?}`, which moves `play_digest`'s first number by text alone), and the digest of what the play
    /// computes beyond the rows: every height map, the beds' depth `river_d`, the slots' `river_extra`, the sea's level and the water's head. With `PROBE_ROWS` set to a file
    /// path the raw text of every row is written there as well.
    /// THE RIVERS-OFF PROBE (the task that cured the owner column's depth and the K of the top bed): the digest of seed 22 at N=32 with the rivers OFF (the default), to be run on the
    /// tree before the cures and on the tree after them, the lines to be compared. It prints `play_digest`'s three numbers and the digest of what the play computes beyond the rows:
    /// every height map, the beds' depth `river_d`, the slots' `river_extra`, the sea's level and the water's head.
    #[test]
    #[ignore = "the digest of seed 22 at N=32 with the rivers off (the default), for the comparison of the tree before the river bookkeeping cures against the tree after them"]
    fn riverbook_probe_digest_of_seed_22_n32_rivers_off() {
        let _g = heavy();
        let set = set_n(32);
        assert!(!set.river.on, "the rivers are off by default");
        let (r, secs) = played(22, &set);
        let d = play_digest(&r);
        let rest = format!("{:?}|{:?}|{:?}|{:?}|{:?}", r.height, r.river_d, r.river_extra, r.sea_level_m, r.water_head);
        println!("[riverbook digest] seed 22 N=32 rivers off, played in {secs:.0} s");
        println!("[riverbook digest] play_digest rows {:016x} beds {:016x} book {:016x}", d.0, d.1, d.2);
        println!("[riverbook digest] heights, river_d, river_extra, sea level, head {:016x}", fnv(&rest));
    }

    #[test]
    #[ignore = "the digest of seed 22 at N=32 with the rivers on, for the comparison of the tree before the kept river bed against the tree after it"]
    fn riverbed_probe_digest_of_seed_22_n32_rivers_on() {
        let _g = heavy();
        let mut set = set_n(32);
        set.river.on = true;
        let (r, secs) = played(22, &set);
        let d = play_digest(&r);
        let mut older = String::new();
        let mut raw = String::new();
        for row in &r.rows {
            let mut x = row.clone();
            let top = std::mem::take(&mut x.river.top);
            older.push_str(&untimed_row(&x));
            for c in &top {
                older.push_str(&format!("|{:?} {:?} {:?} {} {} {} {} {} {}", c.depth_m, c.carved_m, c.length_km, c.x_km, c.y_km, c.area_km2, c.cells, c.mouth_x_km, c.mouth_y_km));
            }
            older.push('\n');
            raw.push_str(&untimed_row(row));
            raw.push('\n');
        }
        let rest = format!("{:?}|{:?}|{:?}|{:?}|{:?}", r.height, r.river_d, r.river_extra, r.sea_level_m, r.water_head);
        println!("[riverbed probe] seed 22 N=32 rivers on, played in {secs:.0} s");
        println!("[riverbed probe] play_digest rows {:016x} beds {:016x} book {:016x}", d.0, d.1, d.2);
        println!("[riverbed probe] rows, canyons by their older fields {:016x}", fnv(&older));
        println!("[riverbed probe] heights, river_d, river_extra, sea level, head {:016x}", fnv(&rest));
        if let Ok(p) = std::env::var("PROBE_ROWS") {
            std::fs::write(&p, raw).expect("the rows' text");
        }
    }

    /// THE RIVER-HISTORY PROBE (the task that made the realm keep each epoch's river extra and bed depths): the digest of seed 22 at N=32 with the rivers ON and again
    /// with them OFF, on the tree before the history and on the tree after it, the lines to be compared. It prints `play_digest`'s three numbers (the rows, the beds and the
    /// book), the digest of what the play computes beyond the rows (every height map, the beds' depth `river_d`, the slots' `river_extra`, the sea's level and the water's head)
    /// and the digest of the relief and the base fraction the play read at every epoch. It reads only what the tree before the history has too.
    #[test]
    #[ignore = "the digest of seed 22 at N=32 with the rivers on and off, for the comparison of the tree before the kept river history against the tree after it"]
    fn river_history_probe_digest_of_seed_22_n32_rivers_on_and_off() {
        let _g = heavy();
        for on in [true, false] {
            let mut set = set_n(32);
            set.river.on = on;
            let (r, secs) = played(22, &set);
            let d = play_digest(&r);
            let rest = format!("{:?}|{:?}|{:?}|{:?}|{:?}", r.height, r.river_d, r.river_extra, r.sea_level_m, r.water_head);
            let read = format!("{:?}|{:?}", r.relief, r.base_frac);
            let arm = if on { "rivers ON" } else { "rivers off" };
            println!("[river history probe] seed 22 N=32 {arm}, played in {secs:.0} s");
            println!("[river history probe] {arm}: play_digest rows {:016x} beds {:016x} book {:016x}", d.0, d.1, d.2);
            println!("[river history probe] {arm}: heights, river_d, river_extra, sea level, head {:016x}", fnv(&rest));
            println!("[river history probe] {arm}: relief and base fraction {:016x}", fnv(&read));
        }
    }

    #[test]
    fn the_switch_is_on_by_default_and_a_plain_cave_is_the_old_cave() {
        // RE-PINNED 11-28 (the lead): the first line said the switch is off until the lead has the measurement. The measurement is in (the drips of seed 22 at
        // N=8: the old column's solver is unmet at every step on limestone, the cured column leaves the water at calcite's saturation) and the switch is on.
        assert!(Settings::default().rock_water, "rock_water is the default since the N=8 measurement");
        // the cave of the old column: no front, no air in the rock, the plain column
        let c = speleo::Cave::new(285.0, 4.5e-4, 4.5e-4, 1.0, 100.0, 300.0);
        assert!(!c.cured && c.front.is_none() && c.gas.is_none());
    }

    /// The lines the scans print for one arm of one seed: the play with the switch as given, the reports, the book, the drips under it (the passages' own years and 2000 yr, the
    /// length of the earlier measurements), the cost. The play does not read the switch: its digest is printed so that the two arms' digests can be compared, in
    /// one process or across two (a cold process pays caches a second play in it does not, so the arm's CPU is read in a process of its own: `ARM`).
    fn scan_arm(seed: u32, n: i32, on: bool, out: &mut String, line: &mut dyn FnMut(String, &mut String)) -> Realm {
        let (casc, all) = spring_ranges();
        let (cpu0, t0) = (cpu_secs(), Instant::now());
        let (a, _) = played(seed, &rw_n(n, on));
        let (cpu_a, wall_a) = (cpu_secs() - cpu0, t0.elapsed().as_secs_f64());
        let da = play_digest(&a);
        line(format!("=== SEED {seed} N={n}, SWITCH {} ===", if on { "ON" } else { "off" }), out);
        line(format!("THE PLAY, switch {}: {cpu_a:.0} CPU-s ({wall_a:.0} s wall), the process's CPU from its start to the play's end (the world and the caches are built in it); the digest of the rows, the beds and the book: {:016x} {:016x} {:016x}", if on { "ON" } else { "off" }, da.0, da.1, da.2), out);
        line(format!("THE BOOK: {}", book_line(&a)), out);
        for l in reports(&a).lines() {
            line(l.to_string(), out);
        }
        for (name, yrs) in [("the passages' own years", None), ("2000 yr (the length of the earlier water-in-the-rock measurements)", Some(2000.0))] {
            let (c0, w0) = (cpu_secs(), Instant::now());
            let drips = a.drips_over(yrs);
            let cpu = cpu_secs() - c0;
            let n_tube = drips.iter().filter(|d| d.kind == DripKind::Tube).count();
            let n_cave = drips.len() - n_tube;
            line(format!("DRIPS, switch {}, runs of {name}: {n_tube} tube families and {n_cave} caves with a drip at the present; {cpu:.1} CPU-s ({:.1} s wall)", if on { "ON" } else { "off" }, w0.elapsed().as_secs_f64()), out);
            for d in &drips {
                for l in site_text(d, &casc, &all).lines() {
                    line(l.to_string(), out);
                }
                if let Ok(o) = &d.outcome {
                    assert!(o.book_ok && o.tracer_ok, "the book of a drip broke");
                }
            }
        }
        a
    }

    fn springs_head(out: &mut String, line: &mut dyn FnMut(String, &mut String)) {
        let (casc, all) = spring_ranges();
        line("THE SPRINGS' RANGES, from the notes' own rows as `speleo__tests` carries them (rock-water-access.md C1, glass-saturation.md 4a):".to_string(), out);
        line(format!("  Cascade (3 springs): pH {}, load {} meq/kg, carbonate {} mmol/kg, Na {}, K {}, Ca {}, Mg {}, SiO2 {} mmol/kg", rg(casc.ph, 2), rg(casc.load, 3), rg(casc.carb, 3), rg(casc.na, 3), rg(casc.k, 4), rg(casc.ca, 4), rg(casc.mg, 4), rg(casc.si, 4)), out);
        line(format!("  under 10 C (the 3 Cascade and the 11 cold NE Iceland rows): pH {}, load {} meq/kg, carbonate {} mmol/kg, Na {}, K {}, Ca {}, Mg {}, SiO2 {} mmol/kg", rg(all.ph, 2), rg(all.load, 3), rg(all.carb, 3), rg(all.na, 3), rg(all.k, 4), rg(all.ca, 4), rg(all.mg, 4), rg(all.si, 4)), out);
        line("  (the lead's brief gave the load as 0.35-0.96 and the pH as 7.2-8.3: the Cascade's own pH and the Cascade's alkalinity range; the load printed above is computed from the three Cascade springs' ions)".to_string(), out);
        line("THE KARST DRIPS THE SPELEO TESTS CARRY: Mg/Ca 0.01-2.45 mol/mol (Wong et al. 2011, Texas drips), a stalagmite 2e-5 to 1 mm/yr (SISAL, Fohlmeister et al. 2020 Sec. 4.2), a soda straw 0.09-0.92 mm/yr (Perrette & Jaillet 2010), cave calcite 4-108 um/yr (Wassenburg 2020 Sec. 5.3.1)".to_string(), out);
    }

    /// The realm the tests below read: the seed's N=32 play with the switch OFF (the switch is read by `drips`, not by the play: a test sets it on the realm it holds).
    fn held_realm() -> &'static Mutex<Realm> {
        static R: OnceLock<Mutex<Realm>> = OnceLock::new();
        R.get_or_init(|| Mutex::new(played(HELD_SEED, &rw_n(32, false)).0))
    }

    /// A seed that holds lava tubes at the present at N=32 (the scans of ONE WATER's tubes use 25 and 29).
    const HELD_SEED: u32 = 25;

    #[test]
    fn n32_rock_water_is_not_in_the_play_and_the_drips_under_it_keep_the_book() {
        let _g = heavy();
        // the same play twice, the switch off and on: every row, every bed and the book are the same
        let (b, _) = played(HELD_SEED, &rw_n(32, true));
        let mut guard = held_realm().lock().unwrap_or_else(|e| e.into_inner());
        let a = &mut *guard;
        assert!(!a.set.rock_water && b.set.rock_water);
        assert_eq!(play_digest(a), play_digest(&b), "the switch moved the play");
        for t in 0..EPOCHS {
            assert_eq!(untimed_row(&a.rows[t]), untimed_row(&b.rows[t]), "epoch {t}: the rows differ");
        }
        assert!(a.rows.iter().all(|x| x.book_ok && x.karst.book_ok) && b.rows.iter().all(|x| x.book_ok && x.karst.book_ok));
        assert!(a.book().expect("the book").same(&a.book0).is_ok() && b.book().expect("the book").same(&b.book0).is_ok());
        // the drips: the same passages under both values of the switch, each run's book exact, the old column's roof the beds as they are, the cured one's cut by the rule
        let off = a.drips();
        let on = b.drips();
        assert!(!off.is_empty(), "seed {HELD_SEED} holds no passage with a drip at N=32");
        assert_eq!(off.len(), on.len());
        for (x, y) in off.iter().zip(&on) {
            assert_eq!((x.kind, x.col, x.host), (y.kind, y.col, y.host));
            assert!(!x.rock_water && y.rock_water);
            // off: the old cave (no front, no air, the plain column), the beds as they are; on: the cured cave, the roof cut
            assert!(!x.cave.cured && x.cave.front.is_none() && x.cave.gas.is_none());
            assert_eq!(x.layers, x.roof.len(), "the old column gets the beds as they are");
            assert!(y.cave.cured && y.cave.gas.is_some() && (y.kind == DripKind::Cave) == y.cave.front.is_none());
            assert!(y.layers >= y.roof.len());
            // the same rock: the roof is the same moles however it is cut
            let (bx, by) = (Book::of(&x.roof).unwrap(), Book::of(&y.roof).unwrap());
            assert_eq!(bx.same(&by), Ok(()));
            // the permeability is the ground water's own for the host: its class and age through `Set::log_k`
            assert_eq!(y.log_k.to_bits(), b.set.ground.log_k(&ground::Rock { lith: y.lith, age_yr: y.age_yr, th_m: 1.0, porosity: 0.1 }).to_bits());
            assert_eq!(y.cave.gas.unwrap().perm_m2.to_bits(), libm::pow(10.0, y.log_k).to_bits());
            for d in [x, y] {
                let o = d.outcome.as_ref().unwrap_or_else(|e| panic!("a drip was refused: {e}"));
                assert!(o.book_ok && o.tracer_ok, "the book of a drip broke");
            }
            // the on run's slices are inside the rule
            let o = y.outcome.as_ref().unwrap();
            assert_eq!(o.roof.layers, y.layers);
            assert!(o.roof.thickness_m.iter().all(|&h| h <= speleo::SLICE_CAP_BOUNDS_M.1 + 1e-9));
        }
        a.set.rock_water = false;
    }

    /// The seed's dry or part-dry tube roof, the switch on, and the water it gives at five cuts of the same rock.
    #[test]
    fn n32_a_tube_roof_s_water_converges_under_finer_slicing() {
        let _g = heavy();
        let mut guard = held_realm().lock().unwrap_or_else(|e| e.into_inner());
        let r = &mut *guard;
        r.set.rock_water = true;
        let drips = r.drips();
        r.set.rock_water = false;
        let site = drips.iter().find(|d| d.kind == DripKind::Tube).expect("a tube roof of the realm");
        assert!(site.rock_water && site.cave.cured);
        let load = |o: &speleo::Outcome| {
            let i = &o.drip.ions;
            (1.0e3 * (i.na + i.k + 2.0 * i.ca + 2.0 * i.mg), 1.0e3 * i.na, 1.0e3 * i.ca, 1.0e3 * i.mg, 1.0e3 * i.si, 1.0e3 * i.k)
        };
        // the roof is one bed's top: cut it into k equal slices (the rule's quarter of the loading distance, about 2 m, and thinner), and by the rule's own grid
        assert_eq!(site.roof.len(), 1, "a tube's roof is its host's top");
        let th = crate::world::chem::weather::layer_thickness_m(&site.roof[0], site.cave.area_m2).unwrap();
        let mut rows: Vec<(String, usize, (f64, f64, f64, f64, f64, f64))> = Vec::new();
        for k in [1usize, 2, 4, 8, 16, 32] {
            let cut = speleo::cut_layer(&site.roof[0], &vec![th / k as f64; k]).unwrap();
            let o = site.run_with(cut).expect("grow");
            assert!(o.book_ok && o.tracer_ok);
            rows.push((format!("{k} equal slices of {:.3} m", th / k as f64), k, load(&o)));
        }
        let ruled = speleo::slice_roof(&site.roof, site.cave.area_m2).unwrap();
        let o_rule = site.run_with(ruled.clone()).expect("grow");
        assert!(o_rule.book_ok && o_rule.tracer_ok);
        rows.push((format!("the rule's grid, {} slices", ruled.len()), ruled.len(), load(&o_rule)));
        println!("tube column {} roof {th:.3} m, run {:.3e} yr, k {:.2e} m2: load meq/kg, Na, Ca, Mg, SiO2, K mmol/kg by the cut", site.col, site.years, libm::pow(10.0, site.log_k));
        for (name, _, w) in &rows {
            println!("  {name:<34} load {:.5} Na {:.5} Ca {:.5} Mg {:.5} SiO2 {:.5} K {:.5}", w.0, w.1, w.2, w.3, w.4, w.5);
        }
        // converging: the water of the cut at 16 slices is nearer to the one at 32 than the one-box water is, on the load, Ca, Mg and SiO2
        let rel = |a: f64, b: f64| if b.abs() > 0.0 { (a - b).abs() / b.abs() } else { (a - b).abs() };
        let (one, mid, fine) = (rows[0].2, rows[4].2, rows[5].2);
        for (name, f) in [("load", (|w: &(f64, f64, f64, f64, f64, f64)| w.0) as fn(&_) -> f64), ("Ca", |w| w.2), ("Mg", |w| w.3), ("SiO2", |w| w.4)] {
            println!("  {name}: one box {:+.1} % of the 32-slice water, 16 slices {:+.1} %, the rule's grid {:+.1} %", 100.0 * (f(&one) - f(&fine)) / f(&fine), 100.0 * (f(&mid) - f(&fine)) / f(&fine), 100.0 * (f(&rows[6].2) - f(&fine)) / f(&fine));
            // (11-28, the lead) A roof thinner than the loading distance is converged in one box. This seed's is 2 m (the loading distance on seed 22's slab is 6 to 9 m)
            // and its water is the same at every cut to the whole-mole remainders (load 0.13939 to 0.13946 meq/kg, 5e-4 of itself), so "nearer than one box"
            // compared two numbers of that noise and failed on it. Held: 16 slices are nearer the 32-slice water than one box is, OR both are within the rule's own
            // stated precision of it (the rule for callers, `speleo.rs`: "within 4.3 % of the limit on load, Na, Ca, Mg and SiO2"); and the rule's grid is within it.
            const RULE_PRECISION: f64 = 0.043;
            let near = |x: f64| rel(x, f(&fine)) <= RULE_PRECISION;
            assert!(rel(f(&mid), f(&fine)) <= rel(f(&one), f(&fine)) + 1e-12 || (near(f(&mid)) && near(f(&one))), "{name}: 16 slices are no nearer the 32-slice water than one box is, and not both within the rule's precision of it");
            assert!(near(f(&rows[6].2)), "{name}: the rule's grid is {:.1} % from the 32-slice water", 100.0 * rel(f(&rows[6].2), f(&fine)));
        }
    }

    #[test]
    #[ignore = "scan: SEEDS (default 22,25,29) at N (default 32), ARMS (default off,on; one arm to a process for a cold CPU count): the tubes' and caves' reports, the drips of every tube and cave at the present, the cost; writes target/planet-cache/wire-n32-<TAG>.txt (TAG default seeds)"]
    fn n32_rock_water_the_drips_of_the_present_off_and_on() {
        let _g = heavy();
        let seeds: Vec<u32> = std::env::var("SEEDS").unwrap_or_else(|_| "22,25,29".to_string()).split(',').filter_map(|s| s.trim().parse().ok()).collect();
        let arms: Vec<bool> = std::env::var("ARMS").unwrap_or_else(|_| "off,on".to_string()).split(',').map(|s| s.trim() == "on").collect();
        let n: i32 = std::env::var("N").ok().and_then(|s| s.parse().ok()).unwrap_or(32);
        let tag = std::env::var("TAG").unwrap_or_else(|_| "seeds".to_string());
        let out = format!("target/planet-cache/wire-n32-{tag}.txt");
        let mut s = String::new();
        let mut line = |t: String, s: &mut String| {
            println!("{t}");
            s.push_str(&t);
            s.push('\n');
        };
        springs_head(&mut s, &mut line);
        for seed in seeds {
            for &on in &arms {
                let _ = scan_arm(seed, n, on, &mut s, &mut line);
                let _ = std::fs::write(&out, &s);
            }
        }
        let _ = std::fs::write(&out, &s);
    }

    #[test]
    #[ignore = "scan: the thick-limestone world (3 km of calcite laid four epochs from the end, the picked water: the world that holds caves at the present), drips off and on; writes target/planet-cache/wire-n32-caves.txt"]
    fn n32_rock_water_the_caves_of_the_thick_limestone_world() {
        let _g = heavy();
        let (casc, all) = spring_ranges();
        let mut s = String::new();
        let mut line = |t: String, s: &mut String| {
            println!("{t}");
            s.push_str(&t);
            s.push('\n');
        };
        springs_head(&mut s, &mut line);
        let (cpu0, t0) = (cpu_secs(), Instant::now());
        let (mut r, lines) = thick_limestone_arm(true, true);
        line(format!("=== THE THICK-LIMESTONE WORLD, seed 22 N=32, the picked water: played in {:.0} CPU-s ({:.0} s wall) ===", cpu_secs() - cpu0, t0.elapsed().as_secs_f64()), &mut s);
        for l in lines.iter().filter(|l| l.contains("held at the present")) {
            line(l.clone(), &mut s);
        }
        line(format!("THE BOOK: {}", book_line(&r)), &mut s);
        for l in reports(&r).lines() {
            line(l.to_string(), &mut s);
        }
        for on in [false, true] {
            r.set.rock_water = on;
            for (name, yrs) in [("the passages' own years", None), ("2000 yr", Some(2000.0))] {
                let (c0, w0) = (cpu_secs(), Instant::now());
                let drips = r.drips_over(yrs);
                line(format!("DRIPS, switch {}, runs of {name}: {} sites; {:.1} CPU-s ({:.1} s wall)", if on { "ON" } else { "off" }, drips.len(), cpu_secs() - c0, w0.elapsed().as_secs_f64()), &mut s);
                for d in &drips {
                    for l in site_text(d, &casc, &all).lines() {
                        line(l.to_string(), &mut s);
                    }
                    if let Ok(o) = &d.outcome {
                        assert!(o.book_ok && o.tracer_ok, "the book of a drip broke");
                    }
                }
            }
        }
        let _ = std::fs::write("target/planet-cache/wire-n32-caves.txt", &s);
    }
}

// ---------------------------------------------------------------------------
// THE PAGE'S DATA (11-28): the three dumps behind the island page's "Water on the land" group, played again with the realm's DEFAULTS as they now are (the ground water on with the
// weathered mantle and the storm by sky, ONE WATER on). They are the film's own dump tests (11-27), ported: they play a realm as the tests above do and write what it holds
// as JSON, in the shapes the film's dumps had, and they change nothing of the physics. The folder is `FILM_DIR` (an environment variable), by default the film's data folder.
// ---------------------------------------------------------------------------

const FILM_DIR_DEFAULT: &str = "target/experiments/film-current-20261127/data";

fn film_dir() -> String {
    std::env::var("FILM_DIR").unwrap_or_else(|_| FILM_DIR_DEFAULT.to_string())
}

fn film_ints<T: std::fmt::Display>(v: impl IntoIterator<Item = T>) -> String {
    let mut s = String::from("[");
    for (i, x) in v.into_iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        s.push_str(&x.to_string());
    }
    s.push(']');
    s
}

fn film_floats(v: impl IntoIterator<Item = f64>, dec: usize) -> String {
    let mut s = String::from("[");
    for (i, x) in v.into_iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        if x.is_finite() {
            s.push_str(&format!("{x:.dec$}"));
        } else {
            s.push_str("null");
        }
    }
    s.push(']');
    s
}

fn film_num(x: f64) -> String {
    if x.is_finite() { format!("{x:.6e}") } else { "null".to_string() }
}

fn film_write(name: &str, body: &str) {
    let dir = film_dir();
    let _ = std::fs::create_dir_all(&dir);
    let p = format!("{dir}/{name}");
    std::fs::write(&p, body).expect("the film's data file");
    println!("[film] wrote {p} ({} bytes)", body.len());
}

/// One bed as the film draws it: its rock's name, kind, epoch, thickness, porosity, and its minerals by share of the solid's volume (the glass apart).
fn film_bed(r: &Realm, b: &Bed) -> String {
    let l = &b.layer;
    let area = r.area_m2();
    let solid_cm3 = island::bulk_volume_m3(l) * 1.0e6 * f64::from(1000 - l.porosity_pm.min(999)) / 1000.0;
    let mut vols: Vec<(String, f64)> = l.phases.iter().map(|&(p, n)| (crate::world::chem::phase::name(p).to_string(), n as f64 * molar_volume(p).unwrap_or(0.0))).collect();
    let cry: f64 = vols.iter().map(|v| v.1).sum();
    let glass = (solid_cm3 - cry).max(0.0);
    vols.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap());
    let ph: Vec<String> = vols.iter().filter(|v| v.1 / solid_cm3.max(1.0e-30) > 5.0e-4).map(|v| format!("[\"{}\",{:.5}]", v.0, v.1 / solid_cm3.max(1.0e-30))).collect();
    format!(
        "{{\"name\":\"{}\",\"kind\":\"{:?}\",\"born\":{},\"age_ka\":{},\"th_m\":{:.3},\"porosity_pm\":{},\"glass\":{:.5},\"phases\":[{}]}}",
        bed_name(b).replace('"', "'"),
        b.kind,
        b.born,
        l.age_ka,
        island::thickness_m(l, area),
        l.porosity_pm,
        glass / solid_cm3.max(1.0e-30),
        ph.join(",")
    )
}

/// THE BED THE REALM KEEPS (`Realm::river_bed`): seed 22, N=32, the defaults with the rivers on. The bed the realm keeps is the incision solver's own bed of the last river epoch
/// (`z1` of `river_epoch`), so along every river cell of that epoch (a land cell of the epoch's start map that drains somewhere and has at least `channel_km2` of catchment)
/// the law's own properties hold of it, to the rounding of an `f32` (the bed is kept as one): (a) the bed is finite and never over the ground the epoch started on (the law only
/// cuts; RESTATED 11-29, THE ROCK RISES: in the rock's frame, where the law only cuts: the bed less the rise of the rock under it over the epoch, `rebound x` the strip at the cell
/// (`river_realm.rs`), is never over the ground the epoch started on. The bed itself is in the sea's frame and rises with its rock where the river cannot cut as fast as the rock
/// comes up, so it can end over the start ground, and the cells where it does are counted and printed), (b) it is never under the base level the solver used (the sea, 0 m: `incise` takes the bed under a river's mouth as 0), and (c) it does not rise going downstream:
/// from every channel head the walk down the epoch's own `down` map finds each bed no higher than the one before it. The numbers are printed.
#[test]
fn the_river_bed_the_realm_keeps_is_the_solvers_cut_bed_and_never_rises_downstream() {
    let _g = heavy();
    let mut set = set_n(32);
    set.river.on = true;
    let (r, secs) = played(22, &set);
    let te = EPOCHS - 1;
    let ground = &r.height[te];
    let drain = drain_map(ground, r.runoff_of(0, te), &r.set);
    let bed = &r.river_bed;
    assert_eq!(bed.len(), N, "one bed a map cell");
    // the rise of the rock under every cell of the epoch: `rebound x` the strip of the columns (the relief law's, the slots' rock taken off the path's total) laid over the map
    let rebound = r.set.rho_continent / r.set.rho_mantle;
    let grid = DatumGrid::new(r.set.grid_n);
    let strip_only: Vec<f64> = (0..r.cols.len()).map(|c| if ground[r.cols[c].cell] > 0 { r.iso_path(c, te).total_m - r.river_extra_kept[te][c] * r.set.epoch_years } else { 0.0 }).collect();
    let channel_km2 = r.set.river.channel_km2;
    let channel = |i: usize| ground[i] > 0 && drain.fate[i] != Fate::Closed && drain.down[i] != NO_CELL && drain.area[i] >= channel_km2;
    // a rounding: one step of the `f32` the bed is kept in (and a micrometre for the beds at the sea)
    let rounding = |x: f64| x.abs() * f64::from(f32::EPSILON) + 1.0e-6;
    let (mut cells, mut cut_cells, mut over_in_sea_frame) = (0usize, 0usize, 0usize);
    let (mut over_ground, mut under_sea) = (Vec::new(), Vec::new());
    let (mut max_over, mut min_bed, mut max_cut) = (f64::NEG_INFINITY, f64::INFINITY, 0.0f64);
    let mut not_finite = Vec::new();
    for i in 0..N {
        if !channel(i) {
            continue;
        }
        cells += 1;
        let b = f64::from(bed[i]);
        if !b.is_finite() {
            not_finite.push((i % W as usize, i / W as usize));
            continue;
        }
        let g = f64::from(ground[i]);
        max_over = max_over.max(b - g);
        min_bed = min_bed.min(b);
        max_cut = max_cut.max(g - b);
        cut_cells += usize::from(g - b > 1.0);
        // (a) in the rock's frame the law only cuts: the bed less the rock's rise is under the ground the epoch started on
        let rise = rebound * grid.at(&strip_only, i % W as usize, i / W as usize);
        over_in_sea_frame += usize::from(b > g + rounding(g));
        if b - rise > g + rounding(g) {
            over_ground.push(((i % W as usize, i / W as usize), g, b - rise));
        }
        if b < -rounding(0.0) {
            under_sea.push(((i % W as usize, i / W as usize), b));
        }
    }
    // (c) every channel head, and the walk down the epoch's own `down` map
    let mut has_up = vec![false; N];
    for i in 0..N {
        if channel(i) {
            let d = drain.down[i] as usize;
            if channel(d) {
                has_up[d] = true;
            }
        }
    }
    let heads: Vec<usize> = (0..N).filter(|&i| channel(i) && !has_up[i]).collect();
    let (mut steps, mut worst_rise) = (0usize, f64::NEG_INFINITY);
    let mut rises = Vec::new();
    for &head in &heads {
        let mut cur = head;
        for _ in 0..N {
            let d = drain.down[cur];
            if d == NO_CELL || !channel(d as usize) {
                break;
            }
            let (a, b) = (f64::from(bed[cur]), f64::from(bed[d as usize]));
            steps += 1;
            worst_rise = worst_rise.max(b - a);
            if b > a + rounding(a) {
                rises.push(((cur % W as usize, cur / W as usize), a, b));
            }
            cur = d as usize;
        }
    }
    println!(
        "[river bed] seed 22 N=32 played in {secs:.0} s; epoch {te}: {cells} river cells ({cut_cells} cut by more than 1 m, the deepest cut {max_cut:.1} m), {} heads, {steps} steps down; the highest bed over its ground {max_over:.4} m (in the sea's frame: {over_in_sea_frame} cells stand over the start ground, the rock having risen under them), the lowest bed {min_bed:.4} m, the worst rise going downstream {worst_rise:.6} m",
        heads.len()
    );
    assert!(cells > 0 && !heads.is_empty() && steps > 0, "the epoch has rivers");
    assert!(cut_cells > 0, "the law cut some bed by more than a metre (else nothing here is tested)");
    assert!(not_finite.is_empty(), "river cells with no bed (NaN or infinite): {} first {:?}", not_finite.len(), &not_finite[..not_finite.len().min(5)]);
    assert!(over_ground.is_empty(), "(a) beds over the ground the epoch started on, in the rock's frame (the bed less the rise of the rock): {} cells, first (cell, ground, bed) {:?}", over_ground.len(), &over_ground[..over_ground.len().min(5)]);
    assert!(under_sea.is_empty(), "(b) beds under the base level of 0 m: {} cells, first {:?}", under_sea.len(), &under_sea[..under_sea.len().min(5)]);
    assert!(rises.is_empty(), "(c) beds that rise going downstream: {} steps, first (cell, bed, the bed downstream) {:?}", rises.len(), &rises[..rises.len().min(5)]);
    // the canyon rows carry the same bed
    for c in &r.rows[te].river.top {
        let i = c.y_km as usize * W as usize + c.x_km as usize;
        assert_eq!(c.bed_solver_m, bed[i], "the canyon's bed is the kept bed under its deepest cell");
        assert!(c.depth_solver_m >= 0.0 && c.depth_solver_m.is_finite(), "the rim stands over the solver's bed");
    }
}

/// D1: seed 22, N=8, the realm's defaults (the ground water, the mantle, the storm by sky and ONE WATER all on) with the rivers on (the rivers are not a default, `river::Set::default` is
/// off, and this dump is of the rivers), played to the present. The last epoch's maps (the ground at the epoch's start, which the
/// rivers cut on, and at its end, which the table was solved on), the table's head and the spring flag of every cell, the drainage of both maps and the bed's depth
/// below the ground, the canyons of every epoch, the long profile of the deepest canyon of the present, and the beds of every land column.
///
/// The profile's `bed` is the river's own bed: the bed the incision solver left along it (`Realm::river_bed`, the solver's `z1` of the last river epoch). `bed_ledger` is
/// what `bed` was in the earlier dumps and is not the river's bed: the ground at the epoch's start less `river_d`, which is the lower of the ground and the solver's bed
/// plus the owner column's own lowering by the relief law (a column's lowering is one number over its whole 8 km block, so the ledger bed steps where two columns meet and
/// stands flat over a block); it is the bed the canyon rows' `depth_m` and `carved_m` are measured to. The canyons carry the solver's bed too: `bed_solver_m` and the
/// rim's depth over it, `depth_solver_m`.
#[test]
#[ignore = "PAGE D1: seed 22, N=8, the defaults (ground water, mantle, storm by sky, ONE WATER on) and the rivers on: ONE play; writes d1-seed22-n8.json to FILM_DIR (default the film's data folder)"]
fn film_d1_seed_22_n8_the_ground_the_water_table_the_rivers() {
    let _g = heavy();
    let n_env: i32 = std::env::var("FILM_N").ok().and_then(|v| v.parse().ok()).unwrap_or(8);
    let mut set = set_n(n_env);
    set.river.on = true;
    // the defaults as they now are, the rivers apart: nothing else is put by hand
    assert!(set.ground.on && set.river.on && set.one_water && set.ground.mantle && set.ground.storm_by_sky.is_some());
    let (r, secs) = played(22, &set);
    println!("[film d1] played in {secs:.0} s; {} columns, {} height maps", r.cols.len(), r.height.len());
    let (w, h) = (W as usize, H as usize);
    let te = EPOCHS - 1;
    let h_start: Vec<i16> = r.height[te].clone();
    let h_end: Vec<i16> = r.height[EPOCHS].clone();
    let net = r.runoff_of(0, te);
    // the table's spring flags: the epoch's own pass again on its end ground, from the head the realm kept (a converged start)
    let pass = r.ground_pass(te, &h_end, false);
    let mut dmax = 0.0f64;
    for i in 0..N {
        if h_end[i] > 0 {
            dmax = dmax.max((pass.sol.head_m[i] - r.water_head[i]).abs());
        }
    }
    println!("[film d1] the pass again on the end ground: largest head difference from the kept head {dmax:.4} m; spring cells {}", pass.sol.spring.iter().filter(|&&b| b).count());
    let d_end = drain_map(&h_end, net, &r.set);
    let d_start = drain_map(&h_start, net, &r.set);
    // the deepest canyon of the present (the last epoch's row) and its long profile on the ground the rivers cut on
    let tops = &r.rows[te].river.top;
    let radius = r.set.relief_radius_km;
    let rim_of = |i: usize| -> i32 { river::window_cells(w, h, i, radius).into_iter().map(|j| i32::from(h_start[j])).max().unwrap_or(i32::from(h_start[i])) };
    let mut prof = String::from("null");
    if let Some(cy) = tops.first() {
        let i0 = (cy.y_km as usize) * w + cy.x_km as usize;
        let bed0 = (f64::from(h_start[i0]) - f64::from(r.river_d[i0])).max(0.0);
        println!("[film d1] the deepest canyon: row says {:.0} m deep ({:.0} m cut by the river) at ({},{}), catchment {} km2, {:.0} km long; recomputed there: rim {} m, ground {} m, bed {:.0} m, depth {:.0} m, river_d {:.0}", cy.depth_m, cy.carved_m, cy.x_km, cy.y_km, cy.area_km2, cy.length_km, rim_of(i0), h_start[i0], bed0, f64::from(rim_of(i0)) - bed0, r.river_d[i0]);
        println!("[film d1] the same canyon on the solver's bed: row says the bed stands at {:.3} m and the rim stands {:.1} m over it; the kept bed there {:.3} m", cy.bed_solver_m, cy.depth_solver_m, r.river_bed[i0]);
        // downstream to the sea (or the map's edge), upstream along the largest tributary
        let mut down_path = vec![i0];
        let mut i = i0;
        while down_path.len() < 400 {
            let d = d_start.down[i];
            if d == NO_CELL || h_start[d as usize] <= 0 {
                break;
            }
            i = d as usize;
            down_path.push(i);
        }
        let mut up_path: Vec<usize> = Vec::new();
        let mut i = i0;
        for _ in 0..60 {
            let (cx, cy2) = ((i % w) as i64, (i / w) as i64);
            let mut best: Option<(u32, usize)> = None;
            for dy in -1..=1i64 {
                for dx in -1..=1i64 {
                    let (x, y) = (cx + dx, cy2 + dy);
                    if (dx == 0 && dy == 0) || x < 0 || y < 0 || x >= w as i64 || y >= h as i64 {
                        continue;
                    }
                    let j = (y as usize) * w + x as usize;
                    if d_start.down[j] as usize == i && h_start[j] > 0 && best.map_or(true, |b| d_start.area[j] > b.0) {
                        best = Some((d_start.area[j], j));
                    }
                }
            }
            match best {
                Some((_, j)) => {
                    up_path.push(j);
                    i = j;
                }
                None => break,
            }
        }
        up_path.reverse();
        let path: Vec<usize> = up_path.into_iter().chain(down_path).collect();
        let cells: Vec<String> = path.iter().map(|&i| format!("[{},{}]", i % w, i / w)).collect();
        let ground: Vec<f64> = path.iter().map(|&i| f64::from(h_start[i])).collect();
        let bed_ledger: Vec<f64> = path.iter().map(|&i| (f64::from(h_start[i]) - f64::from(r.river_d[i])).max(0.0)).collect();
        let bed: Vec<f64> = path.iter().map(|&i| f64::from(r.river_bed[i])).collect();
        let rim: Vec<f64> = path.iter().map(|&i| f64::from(rim_of(i))).collect();
        let area: Vec<u32> = path.iter().map(|&i| d_start.area[i]).collect();
        let at = path.iter().position(|&i| i == i0).unwrap_or(0);
        prof = format!(
            "{{\"cells\":[{}],\"ground\":{},\"bed\":{},\"bed_ledger\":{},\"rim\":{},\"area_km2\":{},\"deepest_index\":{at},\"canyon\":{{\"depth_m\":{:.1},\"carved_m\":{:.1},\"bed_solver_m\":{:.3},\"depth_solver_m\":{:.1}}}}}",
            cells.join(","),
            film_floats(ground, 1),
            film_floats(bed, 3),
            film_floats(bed_ledger, 1),
            film_floats(rim, 1),
            film_ints(area),
            cy.depth_m,
            cy.carved_m,
            cy.bed_solver_m,
            cy.depth_solver_m
        );
    }
    // the canyons of every epoch, as the rows keep them
    let can: Vec<String> = (0..EPOCHS)
        .map(|t| {
            let c: Vec<String> = r.rows[t]
                .river
                .top
                .iter()
                .map(|c| format!("{{\"depth_m\":{:.1},\"carved_m\":{:.1},\"bed_solver_m\":{:.3},\"depth_solver_m\":{:.1},\"length_km\":{:.1},\"x\":{},\"y\":{},\"area_km2\":{},\"mouth\":[{},{}]}}", c.depth_m, c.carved_m, c.bed_solver_m, c.depth_solver_m, c.length_km, c.x_km, c.y_km, c.area_km2, c.mouth_x_km, c.mouth_y_km))
                .collect();
            format!("{{\"t\":{t},\"sky\":\"{}\",\"canyons\":{},\"canyon_km\":{:.1},\"rivers\":{},\"water\":{{\"land_cells\":{},\"spring_cells\":{},\"depth_p10\":{:.2},\"depth_p50\":{:.2},\"depth_p90\":{:.2},\"recharge_mean_m_yr\":{:.4},\"runoff_mean_m_yr\":{:.4},\"springs_m3_yr\":{},\"coast_m3_yr\":{}}},\"top\":[{}]}}", r.rows[t].sky, r.rows[t].river.canyons, r.rows[t].river.canyon_km, r.rows[t].river.rivers, r.rows[t].water.land_cells, r.rows[t].water.spring_cells, r.rows[t].water.depth_p10_m, r.rows[t].water.depth_p50_m, r.rows[t].water.depth_p90_m, r.rows[t].water.recharge_mean_m_yr, r.rows[t].water.runoff_mean_m_yr, film_num(r.rows[t].water.springs_m3_yr), film_num(r.rows[t].water.coast_m3_yr), c.join(","))
        })
        .collect();
    // the columns of the land at the present: where, the ground, the beds top down
    let n = r.set.grid_n as usize;
    let cols: Vec<String> = (0..r.cols.len())
        .filter(|&c| h_end[r.cols[c].cell] > 0)
        .map(|c| {
            let beds: Vec<String> = r.cols[c].beds.iter().rev().map(|b| film_bed(&r, b)).collect();
            format!("{{\"c\":{c},\"x\":{},\"y\":{},\"z\":{},\"beds\":[{}]}}", r.cols[c].at.0, r.cols[c].at.1, h_end[r.cols[c].cell], beds.join(","))
        })
        .collect();
    let head: Vec<f64> = (0..N).map(|i| if h_end[i] > 0 { r.water_head[i] } else { 0.0 }).collect();
    let body = format!(
        "{{\"seed\":22,\"n\":{n},\"w\":{w},\"h\":{h},\"epochs\":{EPOCHS},\"epoch_years\":{:.0},\"settings\":{{\"ground_on\":{},\"river_on\":{},\"one_water\":{}}},\"net_m_yr\":{:.4},\"sea_level_m\":{},\"relief_radius_km\":{radius},\"river_km2\":{},\"wall_s\":{secs:.0},\
\"height_start\":{},\"height_end\":{},\"head_end\":{},\"spring_end\":{},\"spring_m3_yr_end\":{},\"river_d\":{},\"area_start\":{},\"down_start\":{},\"area_end\":{},\"down_end\":{},\
\"profile\":{prof},\"epoch_rows\":[{}],\"columns\":[{}]}}",
        r.set.epoch_years,
        r.set.ground.on,
        r.set.river.on,
        r.set.one_water,
        net,
        film_floats(r.sea_level_m.iter().copied(), 2),
        r.set.river_km2,
        film_ints(h_start.iter()),
        film_ints(h_end.iter()),
        film_floats(head, 1),
        film_ints(pass.sol.spring.iter().map(|&b| u8::from(b))),
        film_floats(pass.sol.spring_m3_yr.iter().copied(), 0),
        film_floats(r.river_d.iter().map(|&x| f64::from(x)), 1),
        film_ints(d_start.area.iter()),
        film_ints(d_start.down.iter().map(|&d| if d == NO_CELL { -1i64 } else { i64::from(d) })),
        film_ints(d_end.area.iter()),
        film_ints(d_end.down.iter().map(|&d| if d == NO_CELL { -1i64 } else { i64::from(d) })),
        can.join(","),
        cols.join(",")
    );
    film_write(&format!("d1-seed22-n{n}.json"), &body);
    check_water(&r);
}

/// D2: the N=32 thick-limestone realm (`thick_limestone`'s play: 3 km of calcite laid on every land column four epochs from the end, the first epoch's start table made again) with the realm's
/// defaults (the ground water, the mantle, the storm by sky and ONE WATER on; the test's own drip pressure, as `thick_limestone` puts it),
/// with a snapshot of every limestone column after each of the four epochs: the ground at its start and end, the water table at its start and end, the limestone beds, the base level, the
/// passages (floor, state, the calcite dissolved and the speleothem laid, the year they captured) and those the stripping unroofed.
#[test]
#[ignore = "PAGE D2: N=32 thick limestone with the defaults (ground water, mantle, storm by sky, ONE WATER on): writes d2-limestone-n32.json to FILM_DIR (default the film's data folder)"]
fn film_d2_n32_thick_limestone_one_water_on() {
    let _g = heavy();
    let mut set = set_n(32);
    set.karst.drip_p_soil_atm = Some(1.0e-2);
    assert!(set.ground.on && set.one_water && set.ground.mantle && set.ground.storm_by_sky.is_some());
    let mut r = Realm::new(world_of(22), &set).expect("the realm");
    while r.t_next < EPOCHS - 4 {
        let row = r.step().expect("the epoch");
        r.rows.push(row);
    }
    let t0 = r.t_next;
    let area = r.area_m2();
    let n_mol = (3000.0 * area * 0.6 / (molar_volume(Phase::Calcite).expect("calcite") * 1.0e-6)).floor() as i64;
    let mut laid = 0;
    for c in 0..r.cols.len() {
        if r.height[t0][r.cols[c].cell] <= 0 {
            continue;
        }
        let mut layer = Layer::new(Origin::Precipitated, r.age_ka(t0 - 1)).with_texture(400, 8);
        layer.add(Phase::Calcite, n_mol).expect("calcite");
        r.cols[c].beds.push(Bed { layer, kind: Kind::Carbonate, born: t0 - 1, meta: None, no_assemblage: None });
        for (e, per) in [(El::Ca, 1i128), (El::C, 1), (El::O, 3)] {
            r.brought[e as usize] -= per * i128::from(n_mol);
        }
        laid += 1;
    }
    reground_all(&mut r, t0 - 1);
    let mut scratch = EpochRow::default();
    r.ground_epoch(t0 - 1, &mut scratch).expect("the start table again");
    r.book0 = r.book().expect("the book");
    println!("[film d2] 3 km of limestone laid on {laid} land columns at epoch {t0}");
    let lid = |l: &caves::Level| format!("[{},{},{},{}]", l.host.0, l.host.1, l.born, (l.y_floor_m * 100.0).round() as i64);
    let mut prev_ids: BTreeMap<usize, Vec<String>> = BTreeMap::new();
    let mut epochs: Vec<String> = Vec::new();
    let (mut made_all, mut unroofed_all) = (0u32, 0u32);
    while r.t_next < EPOCHS {
        let t = r.t_next;
        let row = r.step().expect("the epoch");
        assert!(row.book_ok && row.karst.book_ok, "the book broke at epoch {t}");
        r.rows.push(row);
        let row = r.rows[t].clone();
        let k = &row.karst;
        made_all += k.new_levels;
        unroofed_all += k.destroyed;
        let mut cols: Vec<String> = Vec::new();
        for c in 0..r.cols.len() {
            let (s0, s1) = (r.elev[t][c], r.elev[t + 1][c]);
            if r.karst_beds(c, s1).is_empty() && r.cols[c].caves.is_empty() && !prev_ids.contains_key(&c) {
                continue;
            }
            if s1 <= 0.0 && r.cols[c].caves.is_empty() {
                continue;
            }
            let cell = r.cols[c].cell;
            let beds: Vec<String> = r.karst_beds(c, s1).iter().map(|b| format!("[{:.1},{:.1}]", b.2, b.3)).collect();
            let lv: Vec<String> = r.cols[c]
                .caves
                .iter()
                .map(|l| {
                    format!(
                        "{{\"id\":{},\"z\":{:.2},\"y\":{:.2},\"aperture_cm\":{:.2},\"state\":\"{:?}\",\"born\":{},\"born_yr\":{:.0},\"dry_years\":{:.0},\"dry_since_yr\":{},\"dissolved_mol\":{},\"deposited_mol\":{},\"reflooded\":{}}}",
                        lid(l),
                        l.z_floor_m,
                        l.y_floor_m,
                        l.aperture_cm,
                        l.state,
                        l.born,
                        l.born_yr,
                        l.dry_years,
                        l.dry_since_yr.map_or("null".to_string(), |x| format!("{x:.0}")),
                        l.dissolved_mol,
                        l.deposited_mol,
                        l.reflooded
                    )
                })
                .collect();
            let ids_now: Vec<String> = r.cols[c].caves.iter().map(&lid).collect();
            let gone: Vec<String> = prev_ids.get(&c).map(|p| p.iter().filter(|i| !ids_now.contains(i)).cloned().collect()).unwrap_or_default();
            prev_ids.insert(c, ids_now);
            let tab = |t: Option<f64>| t.map_or("null".to_string(), |x| format!("{x:.2}"));
            cols.push(format!(
                "{{\"c\":{c},\"x\":{},\"y\":{},\"s0\":{:.2},\"s1\":{:.2},\"base\":{:.1},\"table0\":{},\"table1\":{},\"beds\":[{}],\"levels\":[{}],\"unroofed\":[{}]}}",
                r.cols[c].at.0,
                r.cols[c].at.1,
                s0,
                s1,
                r.karst_base_m(&r.height[t + 1], cell),
                tab(if t > 0 { r.table_m(t - 1, c) } else { None }),
                tab(r.table_m(t, c)),
                beds.join(","),
                lv.join(","),
                gone.join(",")
            ));
        }
        println!("[film d2] e{t}: made {} held {} (flooded {} at the table {} dry {}), unroofed {}, speleothem {:.3e} mol; {} columns written", k.new_levels, k.levels, k.flooded, k.water_table, k.dry, k.destroyed, k.speleothem_mol as f64, cols.len());
        epochs.push(format!(
            "{{\"t\":{t},\"sky\":\"{}\",\"row\":{{\"limestone_cols\":{},\"new_levels\":{},\"levels\":{},\"flooded\":{},\"water_table\":{},\"dry\":{},\"destroyed\":{},\"failed_stands\":{},\"dissolved_mol\":{},\"deposited_mol\":{},\"speleothem_mol\":{}}},\"cols\":[{}]}}",
            row.sky, k.limestone_cols, k.new_levels, k.levels, k.flooded, k.water_table, k.dry, k.destroyed, k.failed_stands, k.dissolved_mol, k.deposited_mol, k.speleothem_mol, cols.join(",")
        ));
    }
    let held = r.rows.last().map_or(0, |x| x.karst.levels);
    let spel = r.rows.last().map_or(0, |x| x.karst.speleothem_mol);
    println!("[film d2] over e{t0}-e{}: passages made {made_all}, held at the present {held}, unroofed {unroofed_all}; speleothem {:.3e} mol", EPOCHS - 1, spel as f64);
    let body = format!(
        "{{\"seed\":22,\"n\":32,\"one_water\":true,\"epoch_years\":{:.0},\"first_epoch\":{t0},\"limestone_laid_cols\":{laid},\"limestone_m\":3000,\"made\":{made_all},\"held\":{held},\"unroofed\":{unroofed_all},\"speleothem_mol\":{spel},\"epochs\":[{}]}}",
        r.set.epoch_years,
        epochs.join(",")
    );
    film_write("d2-limestone-n32.json", &body);
    assert!(r.book().expect("the book").same(&r.book0).is_ok());
}

/// D3: SEEDS (default 25,29) at N (default 16), the realm's defaults (the ground water, the mantle, the storm by sky and ONE WATER on): the plume lava columns of the present (the lava laid in the last window), the shield they stand on (the map's own height round the
/// summit: its radial profile and two transects), their tubes (state, length, roof) and the E of the window.
#[test]
#[ignore = "PAGE D3: SEEDS (default 25,29) at N (default 16), the defaults (ground water, mantle, storm by sky, ONE WATER on): the plume columns, the shield and the tubes held at the present; writes d3-seed<S>-n<N>.json to FILM_DIR (default the film's data folder)"]
fn film_d3_the_plume_shield_and_its_tubes_at_the_present() {
    let _g = heavy();
    let seeds: Vec<u32> = std::env::var("SEEDS").unwrap_or_else(|_| "25,29".to_string()).split(',').filter_map(|s| s.trim().parse().ok()).collect();
    let n: i32 = std::env::var("N").ok().and_then(|s| s.parse().ok()).unwrap_or(16);
    let (w, h) = (W as usize, H as usize);
    for seed in seeds {
        let set = set_n(n);
        assert!(set.ground.on && set.one_water && set.ground.mantle && set.ground.storm_by_sky.is_some());
        let (r, secs) = played(seed, &set);
        let t = EPOCHS - 1;
        let h_end: Vec<i16> = r.height[EPOCHS].clone();
        let net = r.runoff_of(0, t);
        let (tb, kr) = (r.tube_report(), r.karst_report());
        println!("[film d3] seed {seed} N={n} ({secs:.0} s): PRESENT tubes held {:.4} (dry {:.4}, partly {:.4}, flooded {:.4}), {:.3} km; made {:.2} filled {:.2} unroofed {:.2}; passages {}", tb.count, tb.dry, tb.partly, tb.flooded, tb.length_km, tb.made, tb.filled, tb.unroofed, kr.levels);
        let mut plume: Vec<String> = Vec::new();
        let mut summit: Option<(i16, usize)> = None;
        for c in 0..r.cols.len() {
            if r.tube_window_yr[c] <= 0.0 || r.tube_e_late_m_yr[c] <= 0.0 {
                continue;
            }
            let cell = r.cols[c].cell;
            let (x0, y0) = ((r.cols[c].at.0 as usize / n as usize) * n as usize, (r.cols[c].at.1 as usize / n as usize) * n as usize);
            for yy in y0..(y0 + n as usize).min(h) {
                for xx in x0..(x0 + n as usize).min(w) {
                    let i = yy * w + xx;
                    if summit.map_or(true, |s| h_end[i] > s.0) {
                        summit = Some((h_end[i], i));
                    }
                }
            }
            let e_late = r.tube_e_late_m_yr[c] * 1.0e6;
            let q_late = match r.start_water.get(t) {
                Some(sw) => sw.late[c].map_or(f64::NAN, |l| l.1 / net),
                None => f64::NAN,
            };
            let tubes: Vec<String> = r.cols[c]
                .tubes
                .iter()
                .map(|tu| {
                    format!(
                        "{{\"born\":{},\"count\":{:.4},\"length_m\":{:.1},\"width_m\":{:.2},\"height_m\":{:.2},\"slope_deg\":{:.2},\"roof_m\":{:.2},\"state\":\"{:?}\",\"dry_m\":{:.1},\"wt_m\":{:.1},\"flooded_m\":{:.1},\"z_floor_m\":{:.1},\"y_floor_m\":{:.1},\"born_yr\":{:.0},\"filled\":{:.3},\"unroofed\":{:.3}}}",
                        tu.born, tu.count, tu.length_m, tu.width_m, tu.height_m, tu.slope_deg, tu.roof_m, tu.state, tu.dry_m, tu.wt_m, tu.flooded_m, tu.z_floor_m, tu.y_floor_m, tu.born_yr, tu.filled, tu.unroofed
                    )
                })
                .collect();
            let beds: Vec<String> = r.cols[c].beds.iter().rev().take(4).map(|b| film_bed(&r, b)).collect();
            let wt = r.water_of(t, c).copied().unwrap_or_default();
            plume.push(format!(
                "{{\"c\":{c},\"x\":{},\"y\":{},\"z_end\":{},\"relief_m\":{:.1},\"window_yr\":{:.0},\"e_window_m_myr\":{:.3},\"e_epoch_m_myr\":{:.3},\"roof_2m_yr\":{},\"lava_m\":{:.2},\"q_over_net\":{},\"spring\":{},\"head_m\":{:.1},\"depth_m\":{:.1},\"tubes\":[{}],\"beds\":[{}]}}",
                r.cols[c].at.0,
                r.cols[c].at.1,
                h_end[cell],
                r.relief[t][c],
                r.tube_window_yr[c],
                e_late,
                r.tube_e_m_yr[c] * 1.0e6,
                film_num(2.0 / (e_late * 1.0e-6).max(1.0e-30)),
                r.tube_lava_m[c],
                film_num(q_late),
                wt.spring,
                wt.head_m,
                wt.depth_m,
                tubes.join(","),
                beds.join(",")
            ));
            println!("[film d3] seed {seed} column {c} at ({},{}): E in the window {e_late:.2} m/Myr, a 2 m roof lasts {:.3e} yr, q/net {q_late:.2e}, spring {}, tubes {}", r.cols[c].at.0, r.cols[c].at.1, 2.0 / (e_late * 1.0e-6).max(1.0e-30), wt.spring, r.cols[c].tubes.iter().map(|t| format!("{:.4} ({:?})", t.count, t.state)).collect::<Vec<_>>().join(", "));
        }
        // the shield: the map's own ground round the summit of the plume's blocks
        let mut shield = String::from("null");
        if let Some((zs, si)) = summit {
            let (sx, sy) = ((si % w) as i64, (si / w) as i64);
            let rmax = 160usize;
            let (mut sum, mut cnt, mut mn, mut mx) = (vec![0.0f64; rmax], vec![0u32; rmax], vec![i16::MAX; rmax], vec![i16::MIN; rmax]);
            for y in (sy - rmax as i64).max(0)..(sy + rmax as i64).min(h as i64) {
                for x in (sx - rmax as i64).max(0)..(sx + rmax as i64).min(w as i64) {
                    let d = (((x - sx) * (x - sx) + (y - sy) * (y - sy)) as f64).sqrt();
                    let k = d.floor() as usize;
                    if k < rmax {
                        let z = h_end[(y as usize) * w + x as usize];
                        sum[k] += f64::from(z);
                        cnt[k] += 1;
                        mn[k] = mn[k].min(z);
                        mx[k] = mx[k].max(z);
                    }
                }
            }
            let mean: Vec<f64> = (0..rmax).map(|k| if cnt[k] > 0 { sum[k] / f64::from(cnt[k]) } else { f64::NAN }).collect();
            let ew: Vec<i16> = ((sx - 120).max(0)..(sx + 120).min(w as i64)).map(|x| h_end[(sy as usize) * w + x as usize]).collect();
            let ns: Vec<i16> = ((sy - 120).max(0)..(sy + 120).min(h as i64)).map(|y| h_end[(y as usize) * w + sx as usize]).collect();
            shield = format!(
                "{{\"summit\":[{sx},{sy}],\"summit_m\":{zs},\"ring_mean_m\":{},\"ring_min_m\":{},\"ring_max_m\":{},\"ring_cells\":{},\"ew\":{{\"x0\":{},\"z\":{}}},\"ns\":{{\"y0\":{},\"z\":{}}}}}",
                film_floats(mean, 1),
                film_ints(mn.iter().map(|&v| if v == i16::MAX { 0 } else { v })),
                film_ints(mx.iter().map(|&v| if v == i16::MIN { 0 } else { v })),
                film_ints(cnt.iter()),
                (sx - 120).max(0),
                film_ints(ew.iter()),
                (sy - 120).max(0),
                film_ints(ns.iter())
            );
            println!("[film d3] seed {seed}: summit {zs} m at ({sx},{sy}) km");
        }
        let body = format!(
            "{{\"seed\":{seed},\"n\":{n},\"one_water\":true,\"epoch_years\":{:.0},\"net_m_yr\":{net:.4},\"wall_s\":{secs:.0},\"present\":{{\"tubes_held\":{:.4},\"dry\":{:.4},\"partly\":{:.4},\"flooded\":{:.4},\"length_km\":{:.4},\"dry_km\":{:.4},\"flooded_km\":{:.4},\"made\":{:.3},\"filled\":{:.3},\"unroofed\":{:.3},\"passages\":{}}},\"plume\":[{}],\"shield\":{shield}}}",
            r.set.epoch_years, tb.count, tb.dry, tb.partly, tb.flooded, tb.length_km, tb.dry_km, tb.flooded_km, tb.made, tb.filled, tb.unroofed, kr.levels, plume.join(",")
        );
        film_write(&format!("d3-seed{seed}-n{n}.json"), &body);
        if r.set.one_water {
            check_water(&r);
        }
    }
}
