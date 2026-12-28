use super::*;
use std::cell::RefCell;
use std::sync::{Arc, Mutex, MutexGuard, OnceLock};

// The realm's rivers (`river_realm.rs`): what the epoch's river was given and what it left, recorded as the epoch runs, and the probes and tests that read the record.
//
// Run: cd target/planet-cache/geolab-u && CARGO_TARGET_DIR=target/planet-cache/geolab-target-u cargo test --offline --release --lib chem::realm::river_realm -- --nocapture --include-ignored

// ---------------------------------------------------------------------------
// THE RECORD: the epoch's river as it was solved (the thread's own, so two plays at once do not mix; nothing is recorded unless a test asked)
// ---------------------------------------------------------------------------

/// Everything one epoch's river was given and left, per map cell or per column.
pub(super) struct Rec {
    pub t: usize,
    pub height: Vec<i16>,
    pub down: Vec<u32>,
    pub area: Vec<u32>,
    pub skip: Vec<bool>,
    pub order: Vec<u32>,
    pub level: Vec<f64>,
    /// The bed at the epoch's start and at its end (`z0`, `z1` of `river_epoch`), and the constant of the law at the start (0: not a channel).
    pub z0: Vec<f64>,
    pub z1: Vec<f64>,
    pub ka: Vec<f64>,
    /// The runoff factor of the cell's K.
    pub rf: Vec<f64>,
    /// The depth below the ground the epoch started with (`river_d` before) and left (after).
    pub depth_prev: Vec<f32>,
    pub depth_new: Vec<f32>,
    /// The column that gave the cell's rock (`usize::MAX`: none).
    pub own: Vec<usize>,
    /// Per column: the relief law's strip over the epoch (0 for a column under the sea), the slot's rock over its block, whether it stands on land, the rock of its stack top down.
    pub strip: Vec<f64>,
    pub extra: Vec<f64>,
    pub on_land: Vec<bool>,
    pub column: Vec<Vec<(f64, river::Lith)>>,
    /// Per column: the thickness of its top bed, m.
    pub top_bed_m: Vec<f64>,
    /// The rocks the solver was given.
    pub strata: river::Strata,
    pub set: river::Set,
    pub years: f64,
    pub grid_n: usize,
    /// `rho_continent / rho_mantle`, the number every column's strip was made with, and the rise of the rock the solver was given at every cell, m/yr (0 off the network).
    pub rebound: f64,
    pub uplift: Vec<f64>,
    /// The discharge of every cell, m3/s (the width of the slot's bed is made of it).
    pub q: Vec<f64>,
}

thread_local! {
    static REC: RefCell<Option<Vec<Rec>>> = const { RefCell::new(None) };
}

/// Start recording the epochs this thread plays.
pub(super) fn start() {
    REC.with(|r| *r.borrow_mut() = Some(Vec::new()));
}

/// The epochs recorded since `start` (the record is off after).
/// Drop the last epoch's record: the implicit coupling solves the epoch again (`Realm::water_and_rivers`), and only its last solve is the epoch's.
pub(super) fn unrecord() {
    REC.with(|r| {
        if let Some(v) = r.borrow_mut().as_mut() {
            v.pop();
        }
    });
}

pub(super) fn take() -> Vec<Rec> {
    REC.with(|r| r.borrow_mut().take().unwrap_or_default())
}

/// Called by `river_epoch` with what it had and left. `strata`: the rocks the solver was given (`None`: a river epoch that cuts in one rock, the top bed's: they are built here
/// from the same stack, for the probes' sake).
pub(super) fn record(
    r: &Realm,
    t: usize,
    net: &river::Net,
    order: &[u32],
    level: &[f64],
    z0: &[f64],
    z1: &[f64],
    ka: &[f64],
    rf: &[f64],
    depth_new: &[f32],
    own: &[usize],
    strip: &[f64],
    extra: &[f64],
    on_land: &[bool],
    strata: Option<&river::Strata>,
    rebound: f64,
    uplift: &[f64],
    q: &[f64],
) {
    if REC.with(|x| x.borrow().is_none()) {
        return;
    }
    let ncols = r.cols.len();
    let column: Vec<Vec<(f64, river::Lith)>> = (0..ncols).map(|c| r.river_strata(c)).collect();
    let area = r.area_m2();
    let top_bed_m: Vec<f64> = (0..ncols).map(|c| r.cols[c].beds.last().map_or(f64::INFINITY, |b| island::thickness_m(&b.layer, area))).collect();
    let grid_n = r.set.grid_n.max(1) as usize;
    let set = r.set.river.clone();
    let strata = match strata {
        Some(s) => s.clone(),
        None => {
            let mut s = river::Strata::new(net.height.len());
            for &iu in order {
                let i = iu as usize;
                if !(ka[i] > 0.0) {
                    continue;
                }
                let rc = if own[i] != usize::MAX { own[i] } else { block_of(i, grid_n) };
                let rocks = river::strata_of(&column[rc], f64::from(net.height[i]), z0[i], |l| river::coefficient(net, i, set.k_of(l, rf[i]) as f32, set.m, set.n, set.channel_km2));
                s.set(i, &rocks);
            }
            s
        }
    };
    let rec = Rec {
        t,
        height: net.height.to_vec(),
        down: net.down.to_vec(),
        area: net.area_km2.to_vec(),
        skip: net.skip.to_vec(),
        order: order.to_vec(),
        level: level.to_vec(),
        z0: z0.to_vec(),
        z1: z1.to_vec(),
        ka: ka.to_vec(),
        rf: rf.to_vec(),
        depth_prev: r.river_d.clone(),
        depth_new: depth_new.to_vec(),
        own: own.to_vec(),
        strip: strip.to_vec(),
        extra: extra.to_vec(),
        on_land: on_land.to_vec(),
        column,
        top_bed_m,
        strata,
        set,
        years: r.set.epoch_years,
        grid_n,
        rebound,
        uplift: uplift.to_vec(),
        q: q.to_vec(),
    };
    REC.with(|x| x.borrow_mut().as_mut().expect("recording").push(rec));
}

/// The column whose block holds cell `i` (`Realm::river_block`).
pub(super) fn block_of(i: usize, n: usize) -> usize {
    let (w, h) = (W as usize, H as usize);
    let (nx, ny) = (w / n, h / n);
    (((i / w) / n).min(ny - 1)) * nx + ((i % w) / n).min(nx - 1)
}

impl Rec {
    pub fn net(&self) -> river::Net<'_> {
        river::Net { w: W as usize, h: H as usize, height: &self.height, down: &self.down, area_km2: &self.area, skip: &self.skip }
    }

    /// The channel cells of the epoch, outlets first.
    pub fn channels(&self) -> impl Iterator<Item = usize> + '_ {
        self.order.iter().map(|&i| i as usize).filter(|&i| self.ka[i] > 0.0)
    }

    pub fn block(&self, i: usize) -> usize {
        block_of(i, self.grid_n)
    }
}

// ---------------------------------------------------------------------------
// THE PLAYS
// ---------------------------------------------------------------------------

fn heavy() -> MutexGuard<'static, ()> {
    static L: Mutex<()> = Mutex::new(());
    L.lock().unwrap_or_else(|e| e.into_inner())
}

fn world22() -> Arc<World> {
    static W: OnceLock<Arc<World>> = OnceLock::new();
    W.get_or_init(|| Arc::new(World::of_seed(22, &Settings::default()))).clone()
}

/// Seed 22 at `n` with the rivers on by hand, every epoch of the river recorded.
fn play_recorded(n: i32) -> (Realm, Vec<Rec>, f64) {
    let mut set = Settings { grid_n: n, ..Settings::default() };
    set.ground.on = true;
    set.river.on = true;
    let mut r = Realm::new(world22(), &set).expect("the realm");
    start();
    let t = std::time::Instant::now();
    r.run().expect("the epochs");
    let secs = t.elapsed().as_secs_f64();
    let recs = take();
    assert_eq!(recs.len(), EPOCHS, "one river a epoch");
    (r, recs, secs)
}

// ---------------------------------------------------------------------------
// THE PROBES (ignored: they print the counts the cures were made from)
// ---------------------------------------------------------------------------

/// PROBE A: the owner column of a river cell. Per epoch, the channel cells, those whose rock is a neighbour's (their block's sample stands under the sea), those whose owner is not
/// the one of the epoch before, and for them what the epoch's strip did to the depth: the depth the cell carried in, the depth it kept (`depth_new`), the depth it would have kept
/// with the strip (and the slot over the block) of the column whose block it stands in, and with the one of the owner it had in the epoch before. Totals over the play.
#[test]
#[ignore = "PROBE A: seed 22 N=32, the rivers on: how many river cells change owner in each epoch and how much depth the change takes (one play, about a minute)"]
fn riverbook_probe_a_owner_changes_seed_22_n32() {
    let _g = heavy();
    let (r, recs, secs) = play_recorded(32);
    println!("[riverbook A] seed 22 N=32 rivers on, played in {secs:.0} s; {} columns", r.cols.len());
    let mut prev_own: Vec<usize> = vec![usize::MAX; N];
    let (mut tot_chan, mut tot_fb, mut tot_ch, mut tot_ch_c, mut tot_lost_blk, mut tot_lost_prev, mut tot_erased) = (0usize, 0usize, 0usize, 0usize, 0.0f64, 0.0f64, 0usize);
    let mut tot_fb_lost = 0.0f64;
    let mut worst: Vec<(f64, usize, usize, usize, usize, f64, f64, f64)> = Vec::new();
    for rec in &recs {
        let (mut n_chan, mut n_fb, mut n_ch, mut n_ch_c, mut n_erased) = (0usize, 0usize, 0usize, 0usize, 0usize);
        let (mut carried, mut kept, mut kept_blk, mut kept_prev, mut lost_blk, mut lost_prev, mut fb_lost) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let mut max_lost = 0.0f64;
        for i in rec.channels() {
            n_chan += 1;
            let blk = rec.block(i);
            let c = rec.own[i];
            let before = rec.level[i] - rec.z0[i];
            let inc = rec.z0[i] - rec.z1[i];
            let sb = (1.0 - rec.rebound) * (rec.strip[blk] + rec.extra[blk]);
            let dep_blk = (before + inc - sb).max(0.0);
            let act = f64::from(rec.depth_new[i]);
            if c != blk {
                n_fb += 1;
                fb_lost += (dep_blk - act).max(0.0);
            }
            let p = prev_own[i];
            if p != usize::MAX && c != usize::MAX && p != c {
                n_ch += 1;
                n_ch_c += usize::from(before > 0.0);
                let sp = (1.0 - rec.rebound) * (rec.strip[p] + rec.extra[p]);
                let dep_prev = (before + inc - sp).max(0.0);
                carried += before;
                kept += act;
                kept_blk += dep_blk;
                kept_prev += dep_prev;
                let lb = (dep_blk - act).max(0.0);
                lost_blk += lb;
                lost_prev += (dep_prev - act).max(0.0);
                n_erased += usize::from(act == 0.0 && before > 0.0);
                if lb > max_lost {
                    max_lost = lb;
                }
                worst.push((lb, rec.t, i % W as usize, i / W as usize, c, before, act, dep_blk));
            }
        }
        println!(
            "[riverbook A] e{:2}: channel cells {:5}, rock from a neighbour (block's sample under the sea) {:4}, owner changed from the epoch before {:4} (carrying depth {:4}, depth erased to 0 {:3}); of the changed: carried in {:9.1} m, kept {:9.1} m, would keep with the block's strip {:9.1} m, with the old owner's strip {:9.1} m; lost to the owner's strip {:9.1} m (vs the old owner's {:9.1} m), the largest {:7.1} m; all fallback cells lost {:9.1} m",
            rec.t, n_chan, n_fb, n_ch, n_ch_c, n_erased, carried, kept, kept_blk, kept_prev, lost_blk, lost_prev, max_lost, fb_lost
        );
        tot_chan += n_chan;
        tot_fb += n_fb;
        tot_ch += n_ch;
        tot_ch_c += n_ch_c;
        tot_lost_blk += lost_blk;
        tot_lost_prev += lost_prev;
        tot_erased += n_erased;
        tot_fb_lost += fb_lost;
        for (i, &o) in rec.own.iter().enumerate() {
            prev_own[i] = o;
        }
    }
    println!(
        "[riverbook A] TOTAL over {EPOCHS} epochs: {tot_chan} channel-cell epochs, {tot_fb} with a neighbour's rock, {tot_ch} owner changes ({tot_ch_c} carrying depth, {tot_erased} erased to 0); depth lost to the owner's strip beyond the block's: {tot_lost_blk:.1} m over the changed cells ({tot_lost_prev:.1} m against the old owner's strip), {tot_fb_lost:.1} m over all the cells with a neighbour's rock"
    );
    worst.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal));
    for w in worst.iter().take(8) {
        println!("[riverbook A] worst: lost {:.1} m at epoch {} cell ({},{}) owner {} carried in {:.1} m, kept {:.1} m, with the block's strip {:.1} m", w.0, w.1, w.2, w.3, w.4, w.5, w.6, w.7);
    }
}

/// PROBE B: the K of a river cell. Per epoch, the channel cells, those whose cut over the epoch is deeper than the top bed is thick, those whose bed ends the epoch below the
/// floor of the top run of beds of one class, the ratio of K (of the top bed's class over the class of the rock the bed ends in), and what the layered solver (`incise_layered`)
/// does to the bed against the law with the top bed's K for the whole cut (`incise`), both from the epoch's own start bed. `old vs z1` is the largest difference between that
/// law and the bed the epoch recorded: 0 on a tree whose epoch cuts with the top bed's K.
#[test]
#[ignore = "PROBE B: seed 22 N=32, the rivers on: how many river cells cut deeper than their top bed is thick, and the K of the bed they end in against the top bed's (one play, about a minute)"]
fn riverbook_probe_b_top_bed_k_seed_22_n32() {
    let _g = heavy();
    let (r, recs, secs) = play_recorded(32);
    println!("[riverbook B] seed 22 N=32 rivers on, played in {secs:.0} s; {} columns", r.cols.len());
    let (mut t_chan, mut t_cut_top_bed, mut t_cut_run, mut t_below, mut t_diff) = (0usize, 0usize, 0usize, 0usize, 0usize);
    let (mut t_dz, mut t_dz_sum, mut t_dz_max) = (0usize, 0.0f64, 0.0f64);
    let mut ratios: Vec<f64> = Vec::new();
    let mut big: Vec<(f64, usize, usize, usize, String, String, f64, f64, f64)> = Vec::new();
    for rec in &recs {
        let (n, steps) = (rec.set.n, rec.set.steps);
        let net = rec.net();
        let set = &rec.set;
        let ka_in = |i: usize, l: river::Lith| river::coefficient(&net, i, set.k_of(l, rec.rf[i]) as f32, set.m, set.n, set.channel_km2);
        // the law with the top bed's K for the whole cut, and the layered one, from the same start
        let mut old_ka = vec![0.0f64; N];
        for i in rec.channels() {
            let rc = if rec.own[i] != usize::MAX { rec.own[i] } else { rec.block(i) };
            old_ka[i] = ka_in(i, rec.column[rc][0].1);
        }
        // (with the rock's rise: the one-rock solver is `incise` to the bit with no rise)
        let mut one_rock = river::Strata::new(N);
        for i in rec.channels() {
            one_rock.set(i, &[river::Stratum { floor_m: f64::NEG_INFINITY, ka: old_ka[i], lith: river::Lith::Crystalline }]);
        }
        let mut z_old = rec.z0.clone();
        river::incise_under_ground(&net, &rec.order, &one_rock, &rec.uplift, &rec.level, (1.0 - rec.rebound) / rec.rebound, n, rec.years, steps, &mut z_old);
        let mut z_new = rec.z0.clone();
        river::incise_under_ground(&net, &rec.order, &rec.strata, &rec.uplift, &rec.level, (1.0 - rec.rebound) / rec.rebound, n, rec.years, steps, &mut z_new);
        let (mut n_chan, mut n_cut_top_bed, mut n_cut_run, mut n_below, mut n_diff, mut n_dz) = (0usize, 0usize, 0usize, 0usize, 0usize, 0usize);
        let mut ratio_e: Vec<f64> = Vec::new();
        let (mut dz_sum, mut dz_max, mut old_vs_z1) = (0.0f64, 0.0f64, 0.0f64);
        for i in rec.channels() {
            n_chan += 1;
            let ground = f64::from(rec.height[i]);
            let rc = if rec.own[i] != usize::MAX { rec.own[i] } else { rec.block(i) };
            let col = &rec.column[rc];
            // the river's cut in the rock's frame: the bed's lowering against the sea and the rise of the rock under it
            let inc = rec.z0[i] - rec.z1[i] + rec.uplift[i] * rec.years;
            n_cut_top_bed += usize::from(inc > rec.top_bed_m[rc]);
            let run0 = col[0].0;
            n_cut_run += usize::from(run0.is_finite() && inc > run0);
            // the rock the bed ends in: the first run whose bottom is under the bed's depth below the ground
            let depth_end = ground - (rec.z1[i] - rec.uplift[i] * rec.years);
            old_vs_z1 = f64::max(old_vs_z1, (z_old[i] - rec.z1[i]).abs());
            if depth_end > run0 {
                n_below += 1;
                let end = col.iter().find(|&&(bottom, _)| depth_end < bottom).unwrap_or(col.last().expect("a rock"));
                let ratio = old_ka[i] / ka_in(i, end.1);
                ratio_e.push(ratio);
                ratios.push(ratio);
                n_diff += usize::from(end.1 != col[0].1);
                big.push((ratio, rec.t, i % W as usize, i / W as usize, col[0].1.label().to_string(), end.1.label().to_string(), run0.min(1.0e9), inc, depth_end));
            }
            let dz = z_new[i] - z_old[i];
            if dz.abs() > 1.0 {
                n_dz += 1;
                dz_sum += dz;
            }
            dz_max = dz_max.max(dz.abs());
        }
        let gm = if ratio_e.is_empty() { f64::NAN } else { (ratio_e.iter().map(|x| x.ln()).sum::<f64>() / ratio_e.len() as f64).exp() };
        let mx = ratio_e.iter().copied().fold(0.0, f64::max);
        println!(
            "[riverbook B] e{:2}: channel cells {:5}, cut deeper than the top bed is thick {:4} (than its run of one class {:4}), bed ends below the top run {:4} (in a different class {:4}); K of the top bed over the end rock: geometric mean {:.2}, largest {:.1}; the layered bed against the top bed's K for the whole cut differs by more than 1 m at {:4} cells (sum {:.0} m, the most {:.1} m); old vs z1 {:.2e} m",
            rec.t, n_chan, n_cut_top_bed, n_cut_run, n_below, n_diff, gm, mx, n_dz, dz_sum, dz_max, old_vs_z1
        );
        t_chan += n_chan;
        t_cut_top_bed += n_cut_top_bed;
        t_cut_run += n_cut_run;
        t_below += n_below;
        t_diff += n_diff;
        t_dz += n_dz;
        t_dz_sum += dz_sum;
        t_dz_max = t_dz_max.max(dz_max);
    }
    ratios.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let med = ratios.get(ratios.len() / 2).copied().unwrap_or(f64::NAN);
    let gm = (ratios.iter().map(|x| x.ln()).sum::<f64>() / ratios.len().max(1) as f64).exp();
    println!(
        "[riverbook B] TOTAL: {t_chan} channel-cell epochs, {t_cut_top_bed} cut deeper than their top bed is thick ({t_cut_run} than its run of one class), {t_below} end below the top run ({t_diff} in a different class); K ratio top/end: median {med:.2}, geometric mean {gm:.2}, over 10 for {}, over 100 for {}, under 1 for {}; layered against the top bed's K for the whole cut: {t_dz} cells differ by more than 1 m (sum {t_dz_sum:.0} m, the most {t_dz_max:.1} m)",
        ratios.iter().filter(|&&x| x > 10.0).count(),
        ratios.iter().filter(|&&x| x > 100.0).count(),
        ratios.iter().filter(|&&x| x < 1.0).count()
    );
    big.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal));
    for b in big.iter().take(8) {
        println!("[riverbook B] largest ratio {:.0}: epoch {} cell ({},{}) {} top run to {} end rock, the top run {:.1} m thick, cut {:.1} m, ends {:.1} m below the ground", b.0, b.1, b.2, b.3, b.4, b.5, b.6, b.7, b.8);
    }
}

/// The canyon of the diagnosis, epoch by epoch: seed 22 N=8 with the rivers on, one play. The deepest canyon's row of every epoch, and for the cell (151,25) (the cell the diagnosis
/// followed: it is in block (18,3), column 108, whose sample cell stands in the sea in some epochs) what its epoch was: the rock's owner and block, the lowering it was given, the
/// depth it carried in and kept, the bed the solver left, and the rock the bed started and ended in.
#[test]
#[ignore = "PROBE C: seed 22 N=8, the rivers on: the diagnosed canyon epoch by epoch (ONE play, about 12 minutes, alone: check `cat /proc/loadavg` first)"]
fn riverbook_probe_c_the_canyon_of_the_diagnosis_seed_22_n8() {
    let _g = heavy();
    // (RIVERBOOK_N: another grid, to try the printing on a short play; the diagnosis is N=8)
    let n: i32 = std::env::var("RIVERBOOK_N").ok().and_then(|v| v.parse().ok()).unwrap_or(8);
    let (r, recs, secs) = play_recorded(n);
    println!("[riverbook C] seed 22 N={n} rivers on, played in {secs:.0} s; {} columns", r.cols.len());
    let (cx, cy) = (151usize, 25usize);
    let i = cy * W as usize + cx;
    let radius = r.set.relief_radius_km;
    for rec in &recs {
        let blk = rec.block(i);
        let row = &r.rows[rec.t].river;
        let deepest = row.top.first().map_or("none".to_string(), |c| format!("{:.1} m deep ({:.1} m carved) at ({},{}), area {}, {:.1} km; solver's bed {:.2} m, rim over it {:.1} m", c.depth_m, c.carved_m, c.x_km, c.y_km, c.area_km2, c.length_km, c.bed_solver_m, c.depth_solver_m));
        if rec.height[i] <= 0 || rec.skip[i] {
            println!("[riverbook C] e{:2} cell ({cx},{cy}): not in the network (ground {} m) | deepest canyon: {deepest}", rec.t, rec.height[i]);
            continue;
        }
        let rim = river::window_cells(W as usize, H as usize, i, radius).into_iter().map(|j| i32::from(rec.height[j])).max().unwrap_or(0);
        if rec.strata.of(i).is_empty() {
            println!("[riverbook C] e{:2} cell ({cx},{cy}): ground {} m, area {} km2: not a channel (under {} km2); carried in {:.1} m, kept {:.1} m | deepest canyon: {deepest}", rec.t, rec.height[i], rec.area[i], rec.set.channel_km2, rec.depth_prev[i], rec.depth_new[i]);
            continue;
        }
        let bed_ground = (f64::from(rec.height[i]) - f64::from(rec.depth_new[i])).max(0.0);
        let own = rec.own[i];
        let (so, eo) = if own != usize::MAX { (rec.strip[own], rec.extra[own]) } else { (0.0, 0.0) };
        let rocks = rec.strata.of(i);
        let end_rock = rocks.iter().find(|s| rec.z1[i] > s.floor_m).unwrap_or(rocks.last().expect("a rock"));
        println!(
            "[riverbook C] e{:2} cell ({cx},{cy}): ground {} m, area {} km2, block {blk} (sample {}), rock from column {} ({} rocks: {}), strip of the block {:.1}+{:.2} m, of the owner {:.1}+{:.2} m; carried in {:.1} m, bed {:.2} -> {:.2} m (cut {:.1} m), kept {:.1} m (canyon {:.1} m under the rim {} m); started in {}, ended in {} | deepest canyon: {deepest}",
            rec.t,
            rec.height[i],
            rec.area[i],
            if rec.on_land[blk] { "on land" } else { "in the sea" },
            if own == usize::MAX { -1 } else { own as i64 },
            rocks.len(),
            rocks.iter().map(|s| format!("{}{}", s.lith.label(), if s.floor_m.is_finite() { format!("@{:.0}", f64::from(rec.height[i]) - s.floor_m) } else { String::new() })).collect::<Vec<_>>().join(" / "),
            rec.strip[blk],
            rec.extra[blk],
            so,
            eo,
            rec.depth_prev[i],
            rec.z0[i],
            rec.z1[i],
            rec.z0[i] - rec.z1[i],
            rec.depth_new[i],
            (f64::from(rim) - bed_ground).max(0.0),
            rim,
            rocks[0].lith.label(),
            end_rock.lith.label(),
        );
    }
    let d = &r.river_d;
    println!("[riverbook C] at the end: river_d at ({cx},{cy}) {:.1} m, the kept solver bed {:.3} m", d[i], r.river_bed[i]);
}

// ---------------------------------------------------------------------------
// THE TESTS OF THE TWO CURES
// ---------------------------------------------------------------------------

/// CURE A: THE DEPTH BELONGS TO THE MAP CELL. Seed 22 at N=32 with the rivers on, played an epoch at a time. In every epoch, for every cell of the river network, the depth the
/// cell keeps (`river_d` after the epoch) is no less than the depth the law lets it start the epoch with (the carried depth, as far as the bed may stand under the ground and over
/// the bed it drains to: `start_bed`) less the lowering of the ground under it, which is the columns' strip and slots laid over the map as the map's own ground is (`DatumGrid`: the mix
/// of the columns round the cell, a column under the sea lowering nothing), whichever column gives the cell's rock; and no cell keeps more than its ground's height.
/// (RESTATED 11-29, the river cell's lowering: the test read the lowering of the column whose block the cell stands in, a step at the block's edge; the ground at the cell is bilinear
/// between the columns' centres, `datum_map`, and the rivers now lower it by the same mix, so the law's bound is read at the mix. Every assert is the one it was, at the cell's own lowering.)
/// (RESTATED AGAIN 11-29, THE ROCK RISES: the lowering the test read is the rock's, `iso_path`'s total over the epoch, and the ground at the cell falls by `(1 - rebound)` of it only, the rest
/// having come up under the ground as the rebound; and the bed, which the old law could only lower, now rises with its rock at most by `rebound x strip` (the solver's lift, at the cell, with no
/// cut at all). So the depth a cell keeps is bounded below by the depth it starts with, less the ground's fall `(1 - rebound) x lowering`, less the bed's whole rise `rebound x strip`; and the
/// depth falls from one epoch to the next by no more than the depth the law lets it start with less what it carried, plus those two. With the strip alone `rebound x strip <= rebound x lowering`
/// the old bounds still held, but they were bounds of the old arithmetic: these are the new one's, sharper by the rebound's share of the whole lowering.) The element book closes in every epoch. The test also
/// counts the cells that have the rock of a neighbour's column (their block's sample stands in the sea) and carry depth, and the depth the neighbour's strip would have taken from
/// them: the cells the test is about.
#[test]
fn n32_the_depth_a_river_cell_keeps_does_not_leave_with_its_owner_and_the_book_closes() {
    let _g = heavy();
    let mut set = Settings { grid_n: 32, ..Settings::default() };
    set.river.on = true;
    let mut r = Realm::new(world22(), &set).expect("the realm");
    let t0 = std::time::Instant::now();
    let (mut n_cells, mut n_neighbour, mut n_carry, mut taken_total, mut n_more_than_owner) = (0usize, 0usize, 0usize, 0.0f64, 0usize);
    let mut worst_drop = f64::NEG_INFINITY;
    while r.t_next < EPOCHS {
        let t = r.t_next;
        let depth_prev = r.river_d.clone();
        let row = r.step().expect("an epoch");
        assert!(row.book_ok && row.th_book_ok, "the book broke at epoch {t}");
        r.rows.push(row);
        let height = r.height[t].clone();
        let drain = drain_map(&height, r.runoff_of(0, t), &r.set);
        let skip: Vec<bool> = (0..N).map(|i| height[i] <= 0 || drain.fate[i] == Fate::Closed).collect();
        let net = river::Net { w: W as usize, h: H as usize, height: &height, down: &drain.down, area_km2: &drain.area, skip: &skip };
        let order = net.downstream_order();
        let level = river::filled(&net, &order);
        let z0 = river::start_bed(&net, &order, &level, &depth_prev);
        // the lowering of the ground of a column's block over the epoch: its strip and its slots, as the epoch's stack cut takes them (a column under the sea has none)
        let lowering_of: Vec<f64> = (0..r.cols.len()).map(|c| if height[r.cols[c].cell] > 0 { r.iso_path(c, t).total_m } else { 0.0 }).collect();
        let lowering = |c: usize| lowering_of[c];
        // the strip alone (the relief law's, without the slots' rock), which the bed's rise is made of
        let strip_of: Vec<f64> = (0..r.cols.len()).map(|c| lowering_of[c] - r.river_extra_kept[t][c] * r.set.epoch_years).collect();
        let rebound = r.set.rho_continent / r.set.rho_mantle;
        let n_blk = r.set.grid_n.max(1) as usize;
        let grid = DatumGrid::new(r.set.grid_n);
        for &iu in &order {
            let i = iu as usize;
            let blk = block_of(i, n_blk);
            // the lowering of the ground at the cell: the columns' laid over the map, as the map's own ground is
            let rock_low = grid.at(&lowering_of, i % W as usize, i / W as usize);
            // the ground at the cell falls by (1 - rebound) of its rock's lowering; the bed rises at most with the rock (`rebound x strip` at the cell)
            let low = (1.0 - rebound) * rock_low;
            let lift = rebound * grid.at(&strip_of, i % W as usize, i / W as usize);
            let before = level[i] - z0[i];
            let new = f64::from(r.river_d[i]);
            n_cells += 1;
            // the law: the depth the cell keeps is the depth it starts with and the bed's cut, less the fall of the ground at the cell, and the bed lowers by no less than the rock rises under it (it is
            // cut by no more than the rock's rise at most, `inc >= -lift`)
            assert!(new >= before - low - lift - 0.05, "epoch {t} cell ({},{}): kept {new} m, started with {before} m, the ground at the cell falls {low} m and the bed rises at most {lift} m", i % W as usize, i / W as usize);
            let drop = f64::from(depth_prev[i]) - new;
            let allowed = (f64::from(depth_prev[i]) - before) + low + lift;
            worst_drop = worst_drop.max(drop - allowed);
            assert!(drop <= allowed + 0.05, "epoch {t} cell ({},{}): the depth fell by {drop} m, the law and the lowering of the ground at the cell allow {allowed}", i % W as usize, i / W as usize);
            assert!(new <= level[i] + 0.05, "epoch {t} cell ({},{}): {new} m under a ground of {}", i % W as usize, i / W as usize, level[i]);
            // the cells that have a neighbour's rock and what the neighbour's lowering would have taken from them
            if let Some(owner) = r.river_owner(i, &height) {
                if owner != blk && before > 0.0 {
                    n_neighbour += 1;
                    n_carry += usize::from(before > 1.0);
                    let by_owner = (1.0 - rebound) * lowering(owner) - low;
                    if by_owner > 1.0 {
                        n_more_than_owner += 1;
                        taken_total += by_owner.min(before);
                    }
                }
            }
        }
        r.river_extra.iter().for_each(|&x| assert!(x >= 0.0 && x.is_finite()));
    }
    let book = r.book().expect("the book");
    assert!(book.same(&r.book0).is_ok(), "the element book of the whole play closes against the first");
    println!(
        "[river A] seed 22 N=32 played an epoch at a time in {:.0} s: {n_cells} network-cell epochs; {n_neighbour} with the rock of a neighbour's column and a carried depth ({n_carry} over 1 m), {n_more_than_owner} of them where the neighbour lowers more than the ground at the cell, which would have taken {taken_total:.0} m from them; the depth falls at most {worst_drop:.4} m more than the law and the lowering of the ground at the cell allow",
        t0.elapsed().as_secs_f64()
    );
    assert!(n_carry > 100 && n_more_than_owner > 100, "the play has no cell with a neighbour's rock and a depth to lose: the test would test nothing ({n_carry}, {n_more_than_owner})");
}

/// CURE B: THE K A RIVER CUTS WITH IS THE K OF THE ROCK IT CUTS. Seed 22 at N=32 with the rivers on, every epoch's river as it was solved (the record). (a) every constant of the law
/// in every rock of every channel cell is the table's K of the rock's class times the cell's runoff factor, over the cell's own area and step (no constant is added), and the
/// constant the cell is given (`ka`) is the one of the rock its bed starts in; (b) for every cell whose bed leaves the rock it started in during the epoch, the bed is no lower than
/// the bed it drains to has left it, plus the height of the rock's floor over that bed, taken down by the strongest K of any rock below it for every one of the epoch's steps
/// (for n = 1 each step is y' = y / (1 + dt ka) at the least: the cut below the floor is the strong rock's); (c) the law with the starting rock's K for the whole cut, from the same
/// start bed, goes under that bound in cells where the cut is layered (so the bound tests something).
/// (RESTATED 11-29, THE ROCK RISES. Three things change, each for one physical reason. (1) The rock's floors rise with the rock, `uplift x years` over the epoch: a bed has left its top rock
/// when it ends under the floor at the epoch's END, `floor + uplift x years` (in the rock's frame, the bed's height less the rock's rise is under the floor), not under the floor's height at the
/// start. (2) The bound's proof read the bed below only ever falling (`zd_k >= zd_final`, so that `u_k = z_k - zd_final` obeys `u_{k+1} >= u_k / (1 + dt ka)`): with the rock rising the bed below
/// can rise in the sea's frame (the first restatement, which changed only (1), failed at epoch 12 cell (213,139): the bed 0.25 m under the old bound). The proof holds in the frame of the cell's own
/// rock, where the floors stand still, the cell's step is the old law's and the bed below can rise only by the difference of the two rocks' rises, `(U_below - U_cell)+ x years` at the most: the
/// bound is then taken from the floor `f0` over a reference bed that low, `m = zd - U_cell x years - (U_below - U_cell)+ x years` (the frame of the cell's rock), and back in the sea's frame it is
/// `U_cell x years + m + (f0 - m) / (1 + dt ka)^steps` (a floor under the reference, `f0 < m`, bounds by `f0` itself); with no rise `m = zd` and it is the bound it was. (3) (c)'s starting-rock
/// law is the one-rock solver with the same rise (`incise` to the last bit with none: `a_cell_of_one_rock_is_cut_as_incise_cuts_it`). The asserts are the ones they were, on the bound of (2).)
#[test]
fn n32_a_river_that_leaves_its_top_bed_is_cut_by_the_rock_it_is_in() {
    let _g = heavy();
    let (r, recs, secs) = play_recorded(32);
    assert!(r.rows.iter().all(|x| x.book_ok && x.th_book_ok), "the book");
    let (mut n_chan, mut n_cross, mut n_ratio10, mut n_old_under, mut n_rocks) = (0usize, 0usize, 0usize, 0usize, 0usize);
    let mut n_on_ground = 0usize;
    let (mut worst, mut worst_old) = (f64::INFINITY, f64::INFINITY);
    for rec in &recs {
        let net = rec.net();
        let set = &rec.set;
        assert_eq!(set.n, 1.0, "the bound below is for n = 1");
        let dt = rec.years / set.steps as f64;
        let steps = set.steps as f64;
        let bound = |i: usize, z: &[f64], f0: f64, ka_s: f64| {
            let d = rec.down[i] as usize;
            let (zd, u_below) = if d != river::NO_CELL as usize && rec.height[d] > 0 && !rec.skip[d] { (z[d], rec.uplift[d]) } else { (0.0, 0.0) };
            // in the frame of the cell's own rock: the bed below stands `zd - u_cell x years` at the end and was never lower than the most it can have risen since (the two rocks' rises differ)
            let m = zd - rec.uplift[i] * rec.years - (u_below - rec.uplift[i]).max(0.0) * rec.years;
            let e = f0 - m;
            rec.uplift[i] * rec.years + m + if e > 0.0 { e / (1.0 + dt * ka_s).powf(steps) } else { e }
        };
        // the law with the starting rock's K for the whole cut, from the same start, the rock rising as it did
        let mut one_rock = river::Strata::new(N);
        for i in rec.channels() {
            let first = rec.strata.of(i)[0];
            one_rock.set(i, &[river::Stratum { floor_m: f64::NEG_INFINITY, ka: first.ka, lith: first.lith }]);
        }
        let mut z_old = rec.z0.clone();
        river::incise_under_ground(&net, &rec.order, &one_rock, &rec.uplift, &rec.level, (1.0 - rec.rebound) / rec.rebound, set.n, rec.years, set.steps, &mut z_old);
        for i in rec.channels() {
            n_chan += 1;
            let rocks = rec.strata.of(i);
            assert_eq!(rocks[0].ka, rec.ka[i], "the constant a cell is given is its starting rock's");
            for s in rocks {
                n_rocks += 1;
                let want = river::coefficient(&net, i, set.k_of(s.lith, rec.rf[i]) as f32, set.m, set.n, set.channel_km2);
                assert_eq!(s.ka, want, "epoch {} cell {i}: the constant of a rock is its class's K from the table, the cell's runoff factor, area and step", rec.t);
            }
            let f0 = rocks[0].floor_m;
            // the floor's height at the epoch's end: it has risen with the rock
            let f_end = f0 + rec.uplift[i] * rec.years;
            // RESTATED 11-29 (the lead; `river::incise_under_ground`). The bound below is the least a bed can stand at when only the river's law lowers it. A bed its river could not
            // hold is now brought down with its ground (the column's strip lowers its valley floors with the rest of its surface), and such a bed is lowered by the hillslope's
            // law, not the river's: it can stand under the river's bound (first seen at epoch 9 cell (29,112): a bed on its ground at 26.000 m, 9e-5 m under the bound). So the
            // bound is asked of the beds that end the epoch under their ground, the river's own; the beds on their ground are counted.
            let ground_end = rec.level[i] - (1.0 - rec.rebound) / rec.rebound * rec.uplift[i] * rec.years;
            let on_ground = rec.z1[i] >= ground_end - 1.0e-6;
            n_on_ground += usize::from(rocks.len() > 1 && f0.is_finite() && rec.z1[i] < f_end && on_ground);
            if rocks.len() > 1 && f0.is_finite() && rec.z1[i] < f_end && !on_ground {
                n_cross += 1;
                let ka_s = rocks[1..].iter().map(|s| s.ka).fold(0.0, f64::max);
                let b = bound(i, &rec.z1, f0, ka_s);
                worst = worst.min(rec.z1[i] - b);
                assert!(rec.z1[i] >= b - 1.0e-6 * f0.abs().max(1.0), "epoch {} cell ({},{}): the bed {} m left its top rock at {f0} m and is under what the strong rock's K allows, {b} m", rec.t, i % W as usize, i / W as usize, rec.z1[i]);
                if rocks[0].ka > 10.0 * ka_s {
                    n_ratio10 += 1;
                }
                let b_old = bound(i, &z_old, f0, ka_s);
                if z_old[i] < f_end && z_old[i] < b_old - 1.0e-6 * f0.abs().max(1.0) {
                    n_old_under += 1;
                    worst_old = worst_old.min(z_old[i] - b_old);
                }
            }
        }
    }
    println!(
        "[river B] seed 22 N=32 played in {secs:.0} s: {n_chan} channel-cell epochs with {n_rocks} rocks, {n_cross} leave the rock they start in ({n_ratio10} into rock of a K ten times lower or more), the bed above the strong rock's bound by {worst:.3} m at the least; the law with the starting rock's K for the whole cut would be under the bound in {n_old_under} of them (by {:.1} m at the most)",
        -worst_old
    );
    println!("[river B] {n_on_ground} channel-cell epochs left their top rock and end on their ground, brought down by it (not asked the river's bound)");
    assert!(n_cross > 1000 && n_ratio10 > 100, "the play has few cells that leave a weak top rock for a strong one ({n_cross}, {n_ratio10}): the test would test little");
    assert!(n_old_under > 100, "the starting rock's K for the whole cut goes under the bound in only {n_old_under} cells");
}

// ---------------------------------------------------------------------------
// THE TESTS OF THE RIVER CELL'S LOWERING: the ground at a river cell falls by the columns' lowerings laid over the map as the map's own ground is (`DatumGrid`)
// ---------------------------------------------------------------------------

/// A field of one value per column, alike nowhere (a column read wrong shows), from a fixed recurrence.
fn column_field(ncols: usize, salt: u64) -> Vec<f64> {
    let mut x = salt.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1;
    (0..ncols)
        .map(|_| {
            x = x.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            ((x >> 11) as f64 / (1u64 << 53) as f64) * 9000.0 - 3000.0
        })
        .collect()
}

/// THE INTERPOLATION. The columns' values laid over the map by `DatumGrid` (the weights `datum_map` is made of), at the block sizes the realm runs at: at a column's own sample cell the
/// value is the column's own, exactly; halfway between two columns' centres it is their mean, exactly; a quarter of the way it is the weighted mean, to rounding; outside the outermost
/// centres it is the edge column's; the corners of the map are the corner columns'; the field of a constant is the constant and the field of a plane (in the columns' own coordinates)
/// is the plane, between the centres and held at the edge, to rounding; and no cell is outside the range of the field.
#[test]
fn the_columns_laid_over_the_map_are_their_own_value_at_their_cell_and_the_mix_between() {
    let (w, h) = (W as usize, H as usize);
    for n in [8usize, 16, 32] {
        let grid = DatumGrid::new(n as i32);
        let (nx, ny) = (w / n, h / n);
        let z = column_field(nx * ny, n as u64);
        let (zmin, zmax) = (z.iter().copied().fold(f64::INFINITY, f64::min), z.iter().copied().fold(f64::NEG_INFINITY, f64::max));
        let col = |bx: usize, by: usize| z[by * nx + bx];
        let (mut own, mut half, mut quarter, mut edge) = (0usize, 0usize, 0usize, 0usize);
        for by in 0..ny {
            for bx in 0..nx {
                let (cx, cy) = (bx * n + n / 2, by * n + n / 2);
                // the column's own sample cell
                assert_eq!(grid.at(&z, cx, cy), col(bx, by), "N={n}: column ({bx},{by}) at its own sample cell");
                own += 1;
                if bx + 1 < nx {
                    // halfway to the next column along x: the cell on the block's edge
                    assert_eq!(grid.at(&z, (bx + 1) * n, cy), 0.5 * (col(bx, by) + col(bx + 1, by)), "N={n}: halfway between ({bx},{by}) and ({},{by})", bx + 1);
                    // a quarter of the way
                    let q = grid.at(&z, cx + n / 4, cy);
                    let want = 0.75 * col(bx, by) + 0.25 * col(bx + 1, by);
                    assert!((q - want).abs() <= 1.0e-9 * (1.0 + want.abs()), "N={n}: a quarter of the way from ({bx},{by}) to ({},{by}): {q} against {want}", bx + 1);
                    half += 1;
                    quarter += 1;
                }
                if by + 1 < ny {
                    assert_eq!(grid.at(&z, cx, (by + 1) * n), 0.5 * (col(bx, by) + col(bx, by + 1)), "N={n}: halfway between ({bx},{by}) and ({bx},{})", by + 1);
                    half += 1;
                }
                if bx + 1 < nx && by + 1 < ny {
                    // the middle of four columns
                    let m = grid.at(&z, (bx + 1) * n, (by + 1) * n);
                    let want = 0.25 * (col(bx, by) + col(bx + 1, by) + col(bx, by + 1) + col(bx + 1, by + 1));
                    assert!((m - want).abs() <= 1.0e-9 * (1.0 + want.abs()), "N={n}: the middle of four columns at ({bx},{by}): {m} against {want}");
                }
            }
        }
        // outside the outermost centres the edge column's value is held, along each axis
        let (x_lo, x_hi, y_lo, y_hi) = (n / 2, (nx - 1) * n + n / 2, n / 2, (ny - 1) * n + n / 2);
        for y in 0..h {
            for x in (0..=x_lo).chain(x_hi..w) {
                let xe = if x <= x_lo { x_lo } else { x_hi };
                assert_eq!(grid.at(&z, x, y), grid.at(&z, xe, y), "N={n}: cell ({x},{y}) is outside the outermost centres along x");
                edge += 1;
            }
        }
        for x in 0..w {
            for y in (0..=y_lo).chain(y_hi..h) {
                let ye = if y <= y_lo { y_lo } else { y_hi };
                assert_eq!(grid.at(&z, x, y), grid.at(&z, x, ye), "N={n}: cell ({x},{y}) is outside the outermost centres along y");
            }
        }
        assert_eq!(grid.at(&z, 0, 0), col(0, 0));
        assert_eq!(grid.at(&z, w - 1, 0), col(nx - 1, 0));
        assert_eq!(grid.at(&z, 0, h - 1), col(0, ny - 1));
        assert_eq!(grid.at(&z, w - 1, h - 1), col(nx - 1, ny - 1));
        // the constant, and the plane in the columns' coordinates, whose column coordinate of a cell is the clamped (cell - n/2) / n
        let c0 = vec![1234.5f64; nx * ny];
        let plane: Vec<f64> = (0..nx * ny).map(|c| 17.0 + 3.5 * (c % nx) as f64 - 2.25 * (c / nx) as f64).collect();
        for y in 0..h {
            for x in 0..w {
                let v = grid.at(&z, x, y);
                assert!(v >= zmin - 1.0e-9 && v <= zmax + 1.0e-9, "N={n}: cell ({x},{y}) holds {v}, outside the field's range {zmin} to {zmax}");
                assert!((grid.at(&c0, x, y) - 1234.5).abs() <= 1.0e-9, "N={n}: the constant field at ({x},{y})");
                let gx = ((x as f64 - (n / 2) as f64) / n as f64).clamp(0.0, (nx - 1) as f64);
                let gy = ((y as f64 - (n / 2) as f64) / n as f64).clamp(0.0, (ny - 1) as f64);
                let want = 17.0 + 3.5 * gx - 2.25 * gy;
                assert!((grid.at(&plane, x, y) - want).abs() <= 1.0e-9, "N={n}: the plane at ({x},{y}): {} against {want}", grid.at(&plane, x, y));
            }
        }
        println!("[river cell] N={n}: {nx} x {ny} columns: {own} own cells, {half} halfway cells, {quarter} quarter cells, {edge} cells outside the outermost centres along x: all as the map's own mix");
    }
}

/// THE ONE PLACE THAT OWNS THE WEIGHTS. `Realm::datum_map` of a field is `DatumGrid::at` of it cell for cell (as an f32: the map's own cast), for fields of every kind, and the columns' own
/// sample cells (`Column::cell`) are the cells where the map is the column's own value. Seed 22 at N=32, the realm made and not played.
#[test]
fn n32_datum_map_is_the_columns_laid_over_the_map_cell_for_cell() {
    let _g = heavy();
    let mut set = Settings { grid_n: 32, ..Settings::default() };
    set.river.on = true;
    let r = Realm::new(world22(), &set).expect("the realm");
    let grid = DatumGrid::new(r.set.grid_n);
    let ncols = r.cols.len();
    let w = W as usize;
    for salt in [1u64, 2, 3] {
        let z = column_field(ncols, salt);
        let d = r.datum_map(&z);
        assert_eq!(d.len(), N);
        let mut n_diff = 0usize;
        for i in 0..N {
            let v = grid.at(&z, i % w, i / w) as f32;
            n_diff += usize::from(d[i].to_bits() != v.to_bits());
        }
        assert_eq!(n_diff, 0, "datum_map of field {salt} differs from the columns laid over the map at {n_diff} cells");
        // the columns' own sample cells
        for c in 0..ncols {
            let cell = r.cols[c].cell;
            assert_eq!(grid.at(&z, cell % w, cell / w), z[c], "column {c}: the map at its own sample cell {cell} is not its own value");
            assert_eq!(d[cell], z[c] as f32, "column {c}: datum_map at its own sample cell");
        }
    }
    // a column's block is where `river_block` says: the cell of every column is in its own block
    for c in 0..ncols {
        let cell = r.cols[c].cell;
        assert_eq!(r.river_block(cell), c, "column {c}'s sample cell stands in another column's block");
    }
}

/// One play of seed 22 at N=32 with the rivers on (the default), every epoch of the river recorded, made once for the tests below that read it.
fn play_n32_once() -> MutexGuard<'static, Option<(Realm, Vec<Rec>, f64)>> {
    static P: Mutex<Option<(Realm, Vec<Rec>, f64)>> = Mutex::new(None);
    let mut g = P.lock().unwrap_or_else(|e| e.into_inner());
    if g.is_none() {
        let _h = heavy();
        *g = Some(play_recorded(32));
    }
    g
}

/// THE DEPTH A RIVER CELL KEEPS FALLS BY THE GROUND'S OWN FALL, AND THE ROCK RISES UNDER THE BED. Seed 22 at N=32, the rivers on, every epoch's river as it was solved (the record): for every
/// cell of the network, the rise of the rock the solver was given is `rebound x` the strip of the columns laid over the map by `DatumGrid` `/ the epoch` (`rebound` = `rho_continent / rho_mantle`,
/// the number every column's strip was made with), and the solver, run again from the epoch's start bed with that rise and the recorded rocks, leaves the recorded bed to the last bit; the depth
/// kept after the epoch is `river::deepen` of the depth it started with, the bed's lowering against the sea and the ground's fall at the cell, which is `(1 - rebound) x` the columns' lowering
/// (strip and slots) laid over the map the same way, and that lowering is what `datum_map` lays over the cell; the slots' rock is, column by column, the sum over the cells it owns of the width of the
/// bed x its length x `((z0 - z1) - (1 - rebound) x strip)` where that is positive; the row's rates are in the rock's frame (the bed's lowering plus `rebound x strip`, against the column's strip).
/// At a column's own sample cell the lowering is the column's own. The book closes on every row.
/// (RESTATED 11-29, THE ROCK RISES: this test pinned `deepen(before, z0 - z1, the columns' whole lowering laid over the map)`, the slot `(z0 - z1 - strip)` and the rows' `e = (z0 - z1) / epoch`,
/// which took the ROCK's lowering off a depth the river could only deepen by its height in the sea's frame, on a rock that stood still. Now: the ground falls by `(1 - rebound)` of the rock's
/// lowering, the bed is lowered against the sea by the solver's answer with the rise in it, the slot is the river's cut beyond the strip in the rock's frame, `(z0 - z1) + rebound x strip - strip`,
/// and the rates are in the rock's frame. The old arithmetic is counted below, to show the test would see it.)
#[test]
fn n32_the_depth_a_river_cell_keeps_falls_by_the_columns_laid_over_the_map() {
    let g = play_n32_once();
    let (r, recs, secs) = g.as_ref().expect("the play");
    assert!(r.rows.iter().all(|x| x.book_ok && x.th_book_ok), "the book");
    let book = r.book().expect("the book");
    assert!(book.same(&r.book0).is_ok(), "the element book of the whole play closes against the first");
    let rebound = r.set.rho_continent / r.set.rho_mantle;
    assert!(rebound > 0.8 && rebound < 0.85, "the rebound is the realm's own rho_c / rho_m: {rebound}");
    let w = W as usize;
    let (mut n_step_differs, mut n_old_differs, mut worst_gap, mut n_own, mut n_lift, mut n_slot) = (0usize, 0usize, 0.0f64, 0usize, 0usize, 0usize);
    for rec in recs {
        assert_eq!(rec.rebound, rebound, "epoch {}: the rebound the river was given", rec.t);
        let grid = DatumGrid::new(rec.grid_n as i32);
        let low_all: Vec<f64> = (0..rec.strip.len()).map(|c| rec.strip[c] + rec.extra[c]).collect();
        // (the lowering as the map lays it over the cells)
        let d_map = r.datum_map(&low_all);
        for &iu in &rec.order {
            let i = iu as usize;
            let low = grid.at(&low_all, i % w, i / w);
            assert_eq!(d_map[i], low as f32, "epoch {} cell {i}: the lowering is not what datum_map lays over the cell", rec.t);
            // the rock's rise under the bed: rebound x the strip laid over the map, per year
            let strip_i = grid.at(&rec.strip, i % w, i / w);
            assert_eq!(rec.uplift[i], rebound * strip_i / rec.years, "epoch {} cell ({},{}): the rise of the rock the solver was given", rec.t, i % w, i / w);
            n_lift += usize::from(rec.uplift[i] > 0.0);
            let before = (rec.level[i] - rec.z0[i]).max(0.0);
            let want = river::deepen(before as f32, rec.z0[i] - rec.z1[i], (1.0 - rebound) * low);
            assert_eq!(rec.depth_new[i], want, "epoch {} cell ({},{}): the depth kept is not deepen(start depth {before}, the bed's lowering against the sea {}, the ground's fall (1 - rebound) x {low})", rec.t, i % w, i / w, rec.z0[i] - rec.z1[i]);
            // the old rule of the cell: the whole rock-frame lowering of the block's column taken off; and the old rule of the depth: the rock's whole lowering at the cell taken off
            let step = river::deepen(before as f32, rec.z0[i] - rec.z1[i], (1.0 - rebound) * low_all[rec.block(i)]);
            n_step_differs += usize::from(step != want);
            worst_gap = worst_gap.max(f64::from((step - want).abs()));
            n_old_differs += usize::from(river::deepen(before as f32, rec.z0[i] - rec.z1[i], low) != want);
        }
        // UNDER ITS GROUND (11-29, `river::incise_under_ground`): no channel's bed ends the epoch over the ground beside it (the filled ground it started under less the ground's
        // fall, `(1 - rebound) / rebound` for each metre of its rock's rise), unless it stands at the lip of the bed it drains to
        let fall_per_rise = (1.0 - rec.rebound) / rec.rebound;
        for i in rec.channels() {
            let ground_end = rec.level[i] - fall_per_rise * rec.uplift[i] * rec.years;
            let d = rec.down[i] as usize;
            let zd = if rec.height[d] > 0 && !rec.skip[d] { rec.z1[d] } else { 0.0 };
            assert!(rec.z1[i] <= ground_end + 1.0e-6 || rec.z1[i] <= zd + 1.0e-9, "epoch {} cell ({},{}): the bed ends at {} m over its ground at {ground_end} m (the bed it drains to at {zd} m)", rec.t, i % w, i / w, rec.z1[i]);
        }
        // the solver given the same rise and the same rocks from the same start leaves the same bed, to the last bit
        let mut z = rec.z0.clone();
        river::incise_under_ground(&rec.net(), &rec.order, &rec.strata, &rec.uplift, &rec.level, (1.0 - rec.rebound) / rec.rebound, rec.set.n, rec.years, rec.set.steps, &mut z);
        assert!(rec.order.iter().all(|&i| z[i as usize].to_bits() == rec.z1[i as usize].to_bits()), "epoch {}: the solver run again with the recorded rise leaves another bed", rec.t);
        // the columns' own sample cells
        for c in 0..rec.strip.len() {
            let cell = r.cols[c].cell;
            assert_eq!(grid.at(&rec.strip, cell % w, cell / w), rec.strip[c], "epoch {} column {c}: the strip at its own sample cell", rec.t);
            assert_eq!(grid.at(&low_all, cell % w, cell / w), low_all[c], "epoch {} column {c}: the lowering at its own sample cell", rec.t);
            n_own += 1;
        }
        // the slots' rock, column by column: the width of the bed x its length x the river's cut beyond the column's strip, in the rock's frame `(z0 - z1) + rebound x strip - strip`
        let block_m2 = (rec.grid_n * rec.grid_n) as f64 * 1.0e6;
        let mut extra = vec![0.0f64; rec.strip.len()];
        // the row's rates, in the rock's frame, and the counts
        let (mut e_sum, mut e_col_sum, mut n_chan, mut n_faster, mut n_cut) = (0.0f64, 0.0f64, 0u32, 0u32, 0u32);
        for i in rec.channels() {
            let strip_i = grid.at(&rec.strip, i % w, i / w);
            let inc = rec.z0[i] - rec.z1[i];
            let cut = inc + rebound * strip_i;
            let d = rec.down[i] as usize;
            let vol = rec.set.width_m(rec.q[i]) * river::step_m(i, d, w) * (inc - (1.0 - rebound) * strip_i).max(0.0);
            n_slot += usize::from(vol > 0.0);
            if rec.own[i] != usize::MAX {
                extra[rec.own[i]] += vol / block_m2;
            }
            e_sum += cut / rec.years * 1.0e6;
            e_col_sum += strip_i / rec.years * 1.0e6;
            n_chan += 1;
            n_faster += u32::from(cut > strip_i + 1.0);
            n_cut += u32::from(cut >= 1.0);
        }
        for c in 0..rec.strip.len() {
            assert!((extra[c] - rec.extra[c]).abs() <= 1.0e-12 * (1.0 + rec.extra[c].abs()), "epoch {} column {c}: the slots' rock {} against the cells' sum {}", rec.t, rec.extra[c], extra[c]);
        }
        let row = &r.rows[rec.t].river;
        assert_eq!(row.channel_cells, n_chan);
        assert_eq!(row.faster_cells, n_faster, "epoch {}: the cells that cut faster than the ground lowers (the rock's frame)", rec.t);
        assert_eq!(row.cut_cells, n_cut, "epoch {}: the cells cut 1 m or more (the rock's frame)", rec.t);
        let (mean, mean_col) = (e_sum / f64::from(n_chan.max(1)), e_col_sum / f64::from(n_chan.max(1)));
        assert!((row.e_riv_mean_m_myr - mean).abs() <= 1.0e-9 * (1.0 + mean.abs()), "epoch {}: the mean cut of the row {} against the cells' {mean}", rec.t, row.e_riv_mean_m_myr);
        assert!((row.e_col_mean_m_myr - mean_col).abs() <= 1.0e-9 * (1.0 + mean_col.abs()), "epoch {}: the mean strip of the row {} against the columns laid over the map {mean_col}", rec.t, row.e_col_mean_m_myr);
    }
    println!(
        "[river cell] seed 22 N=32 played in {secs:.0} s: {n_net_total} network-cell epochs ({n_lift} with a rock that rises); the depth kept is deepen() of the bed's lowering against the sea and (1 - rebound {rebound:.4}) x the columns' lowering laid over the map at all of them, the rise of the rock is rebound x the strip laid over the map at all of them, the solver run again with it gives the recorded bed to the bit, {n_slot} cells took rock for a slot and the columns' slots are their sums, the row's rates are in the rock's frame; the old arithmetic (the rock's whole lowering off the depth) would have kept another depth at {n_old_differs} cells; the block's whole lowering (a step at the block's edge) at {n_step_differs} (by {worst_gap:.1} m at the most); {n_own} column-epochs at their own cells exact; the book closes on every row and over the play",
        n_net_total = recs.iter().map(|rec| rec.order.len()).sum::<usize>(),
    );
    assert!(n_step_differs > 100, "the block's own rule and the map's differ at only {n_step_differs} cells: the test would test little");
    assert!(n_old_differs > 1000 && n_lift > 1000 && n_slot > 100, "the play has few cells for the old arithmetic to differ at, that rise, that take a slot ({n_old_differs}, {n_lift}, {n_slot}): the test would test little");
}

/// A LAND CELL IN A BLOCK WHOSE SAMPLE IS IN THE SEA, next to land columns that lower. Its ground falls by the mix of its land neighbours' lowering and the sea column's none, by its place between
/// their centres (the straight line the map's ground is): the depth it keeps falls by that and not by 0 (the block's own, the old rule) and not by one neighbour's whole lowering. Seed 22 at
/// N=32, every epoch: the cells of the network whose block's sample stands in the sea, with no clamp at 0 in the depth, fall by the lowering as the columns laid over the map give it, to the
/// rounding of an f32; of those whose lowering is over 1 m and more than 1 m from every land neighbour's whole lowering, the depth falls by neither. One is printed.
/// (RESTATED 11-29, THE ROCK RISES: "the lowering" of this test is the ground's fall at the cell, `(1 - rebound)` of the columns' rock lowering laid over the map, and the neighbours' whole
/// lowerings it is read against are their ground's falls, `(1 - rebound)` of theirs: the depth kept is `deepen(before, z0 - z1, (1 - rebound) x low)`, and `before + inc - kept` is that
/// ground fall wherever the depth is not clamped at 0. Nothing else of the test is changed.)
#[test]
fn n32_a_land_cell_in_a_block_whose_sample_is_in_the_sea_falls_by_the_mix_of_its_neighbours() {
    let g = play_n32_once();
    let (_, recs, _) = g.as_ref().expect("the play");
    let (w, n) = (W as usize, 32usize);
    let (nx, ny) = (w / n, H as usize / n);
    let rebound = recs[0].rebound;
    let (mut n_sea_cells, mut n_checked, mut n_between) = (0usize, 0usize, 0usize);
    let mut shown: Option<String> = None;
    let mut best = 0.0f64;
    for rec in recs {
        let grid = DatumGrid::new(rec.grid_n as i32);
        let low_all: Vec<f64> = (0..rec.strip.len()).map(|c| rec.strip[c] + rec.extra[c]).collect();
        for &iu in &rec.order {
            let i = iu as usize;
            let blk = rec.block(i);
            if rec.on_land[blk] || rec.height[i] <= 0 {
                continue;
            }
            n_sea_cells += 1;
            let low = (1.0 - rebound) * grid.at(&low_all, i % w, i / w);
            let before = (rec.level[i] - rec.z0[i]).max(0.0);
            let inc = rec.z0[i] - rec.z1[i];
            let kept = f64::from(rec.depth_new[i]);
            // the land columns round the cell's block, and their whole lowerings
            let (bx, by) = (blk % nx, blk / nx);
            let mut neigh: Vec<f64> = Vec::new();
            for dy in -1i64..=1 {
                for dx in -1i64..=1 {
                    let (px, py) = (bx as i64 + dx, by as i64 + dy);
                    if (dx == 0 && dy == 0) || px < 0 || py < 0 || px >= nx as i64 || py >= ny as i64 {
                        continue;
                    }
                    let k = py as usize * nx + px as usize;
                    if rec.on_land[k] && low_all[k] > 0.0 {
                        neigh.push((1.0 - rebound) * low_all[k]);
                    }
                }
            }
            // no clamp at 0: the depth kept is the depth it started with and the cut, less the lowering (to the f32 the depth is kept in)
            if before + inc - low > 1.0 {
                n_checked += 1;
                let tol = 2.0e-4 * (1.0 + kept);
                assert!(((before + inc - kept) - low).abs() <= tol, "epoch {} cell ({},{}): the depth fell by {} m, the ground at the cell lowers by {low} m", rec.t, i % w, i / w, before + inc - kept);
                if low > 1.0 && !neigh.is_empty() && neigh.iter().all(|&l| (low - l).abs() > 1.0) {
                    n_between += 1;
                    // not by nothing (the block's own lowering, a column under the sea), not by a neighbour's whole
                    assert!(((before + inc - kept) - 0.0).abs() > 1.0);
                    for &l in &neigh {
                        assert!(((before + inc - kept) - l).abs() > 1.0, "epoch {} cell ({},{}): the depth fell by a neighbour's whole lowering {l} m", rec.t, i % w, i / w);
                    }
                    let (lo, hi) = (neigh.iter().copied().fold(f64::INFINITY, f64::min), neigh.iter().copied().fold(0.0, f64::max));
                    assert!(low < hi + 1.0e-9, "epoch {} cell ({},{}): the lowering {low} m is over every land neighbour's (the most {hi} m, the least {lo} m)", rec.t, i % w, i / w);
                    if low > best {
                        best = low;
                        shown = Some(format!(
                            "epoch {} cell ({},{}) in block {blk} (sample in the sea), ground {} m: carried in {before:.1} m, cut {inc:.1} m, kept {kept:.1} m: fell by {:.1} m = the lowering of the ground there {low:.1} m; its land neighbours' whole lowerings {:?} m; the old rule: {:.1} m",
                            rec.t,
                            i % w,
                            i / w,
                            rec.height[i],
                            before + inc - kept,
                            neigh.iter().map(|l| (l * 10.0).round() / 10.0).collect::<Vec<_>>(),
                            (1.0 - rebound) * low_all[blk]
                        ));
                    }
                }
            }
        }
    }
    println!("[river cell] {n_sea_cells} network-cell epochs on land in a block whose sample is in the sea; {n_checked} with a depth to lose, all fall by the map's own lowering; {n_between} of them by a mix that is neither 0 nor a neighbour's whole lowering. {}", shown.unwrap_or_default());
    assert!(n_sea_cells > 100 && n_checked > 20 && n_between > 5, "the play has few land cells in a sea block with a depth to lose ({n_sea_cells}, {n_checked}, {n_between}): the test would test little");
}

// ---------------------------------------------------------------------------
// THE PROBE OF THE RIVER CELL'S LOWERING (ignored: it prints what the epoch's rivers did, to be run on the tree before the change and on the tree after it)
// ---------------------------------------------------------------------------

/// The deepest canyon of every epoch, the channel cells, the rock the slots took, and the book, for seed 22 at N=32 with the rivers on (the default): the lines to be compared between
/// the tree where a river cell's bed was cut on rock that stood still and the tree where the rock rises through the epoch (`incise_layered`'s `uplift`). Per epoch also the rise of the rock
/// under the channel cells (m/Myr, the columns' strip laid over the map x rebound / epoch: mean and largest), the slope of the solver's bed over the channel cells at the epoch's end (`z1`,
/// m/m: mean, largest, and the cells whose bed ended under the bed they drain to), and the river step's own seconds. At the present (the last epoch) the slope's quantiles. PRINTS ONLY.
#[test]
#[ignore = "PROBE: seed 22 N=32, the rivers on: the deepest canyon, the channel cells, the uplift, the slopes and the slots' rock of every epoch, the book (one play)"]
fn rivercell_probe_the_epochs_rivers_seed_22_n32() {
    let _g = heavy();
    let cpu0 = cpu_secs();
    let (r, recs, secs) = play_recorded(32);
    let cpu = cpu_secs() - cpu0;
    println!("[rivercell probe] seed 22 N=32 rivers on, played in {secs:.0} s wall ({cpu:.0} CPU-s of the process, the world and the caches built in it); the river step's own seconds {:.1}; the book exact on every row: {}", r.rows.iter().map(|x| x.river.secs).sum::<f64>(), r.rows.iter().all(|x| x.book_ok && x.th_book_ok));
    let (mut extra_km3, mut extra_m_cols) = (0.0f64, 0.0f64);
    for (t, row) in r.rows.iter().enumerate() {
        let rv = &row.river;
        let rec = &recs[t];
        let deepest = rv.top.first().map_or("none".to_string(), |c| format!("{:.2} m deep ({:.2} m carved) at ({},{}), area {}, {:.1} km", c.depth_m, c.carved_m, c.x_km, c.y_km, c.area_km2, c.length_km));
        extra_km3 += rv.extra_km3;
        extra_m_cols += r.river_extra_kept[t].iter().sum::<f64>() * r.set.epoch_years;
        let (up_mean, up_max) = rec_stats(rec.channels().map(|i| rec.uplift[i] * 1.0e6));
        let slopes: Vec<f64> = channel_slopes(rec);
        let (s_mean, s_max) = rec_stats(slopes.iter().copied());
        let pits = rec.channels().filter(|&i| bed_pit(rec, i)).count();
        let pit_max = rec.channels().map(|i| bed_below(rec, i) - rec.z1[i]).fold(0.0f64, f64::max);
        // the rivers that sit on the ground: channel cells that keep no depth under it at the epoch's end, and those whose solver's bed ended over the ground the epoch started on
        let on_ground = rec.channels().filter(|&i| rec.depth_new[i] == 0.0).count();
        let bed_over = rec.channels().filter(|&i| rec.z1[i] > f64::from(rec.height[i]) + 1.0e-6).count();
        println!(
            "[rivercell probe] e{t:2}: book {}, channel cells {:5} (cut {:5}, faster than the column {:5}), canyons {:3} ({:.0} km), depth mean {:.2} m max {:.2} m, rock the slots took {:.4} km3 | uplift mean {:.1} max {:.1} m/Myr | slope of the bed mean {:.4} max {:.4} ({pits} cells under the bed they drain to, the deepest pit {pit_max:.3} m) | on the ground (depth 0) {on_ground}, bed over the start ground {bed_over} | {:.2} s; deepest canyon: {deepest}",
            if row.book_ok && row.th_book_ok { "ok" } else { "BROKEN" },
            rv.channel_cells,
            rv.cut_cells,
            rv.faster_cells,
            rv.canyons,
            rv.canyon_km,
            rv.depth_mean_m,
            rv.depth_max_m,
            rv.extra_km3,
            up_mean,
            up_max,
            s_mean,
            s_max,
            rv.secs
        );
    }
    println!("[rivercell probe] TOTAL over {} epochs: the rock the slots took {extra_km3:.4} km3 (the sum of river_extra over the columns and epochs, m: {extra_m_cols:.4}); river_d at the end: {} cells deeper than 0, the deepest {:.2} m", r.rows.len(), r.river_d.iter().filter(|&&d| d > 0.0).count(), r.river_d.iter().copied().fold(0.0f32, f32::max));
    // the present: the slopes of the channel cells of the last epoch's bed
    let rec = recs.last().expect("an epoch");
    let mut slopes = channel_slopes(rec);
    slopes.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let q = |f: f64| slopes[((slopes.len() - 1) as f64 * f) as usize];
    let (mean, max) = rec_stats(slopes.iter().copied());
    println!(
        "[rivercell probe] THE PRESENT (epoch {}): {} channel cells; slope of the bed mean {mean:.4}, max {max:.4}; quantiles 10 % {:.4}, median {:.4}, 90 % {:.4}, 99 % {:.4}; over 0.1 (a steep island torrent): {}; over 0.3: {}; uplift of the rock mean {:.1} max {:.1} m/Myr",
        rec.t,
        slopes.len(),
        q(0.1),
        q(0.5),
        q(0.9),
        q(0.99),
        slopes.iter().filter(|&&s| s > 0.1).count(),
        slopes.iter().filter(|&&s| s > 0.3).count(),
        rec_stats(rec.channels().map(|i| rec.uplift[i] * 1.0e6)).0,
        rec_stats(rec.channels().map(|i| rec.uplift[i] * 1.0e6)).1,
    );
}

/// (mean, largest) of a stream of numbers (0, 0 for none).
fn rec_stats(v: impl Iterator<Item = f64>) -> (f64, f64) {
    let (mut n, mut sum, mut max) = (0usize, 0.0f64, 0.0f64);
    for x in v {
        n += 1;
        sum += x;
        max = max.max(x);
    }
    (sum / n.max(1) as f64, max)
}

/// The bed the cell drains to at the end of the epoch: the solver's bed of the cell it drains to if that is land of the network, else the sea's 0 (as the solver reads it).
fn bed_below(rec: &Rec, i: usize) -> f64 {
    let d = rec.down[i] as usize;
    if rec.height[d] > 0 && !rec.skip[d] { rec.z1[d] } else { 0.0 }
}

/// The slope of the solver's bed over each channel cell at the epoch's end: its height over the bed it drains to, over the step's length.
fn channel_slopes(rec: &Rec) -> Vec<f64> {
    rec.channels().map(|i| (rec.z1[i] - bed_below(rec, i)) / river::step_m(i, rec.down[i] as usize, W as usize)).collect()
}

/// Whether the bed of a channel cell ended under the bed it drains to (the pit a difference in the rock's rise can open: `river::incise_layered`).
fn bed_pit(rec: &Rec, i: usize) -> bool {
    rec.z1[i] < bed_below(rec, i) - 1.0e-9
}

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

// ---------------------------------------------------------------------------
// PROBE Y (11-29, the lead): the two open items after the rivers lane, measured before any cure
// ---------------------------------------------------------------------------

/// Seed 22 at `n`, rivers on, the relief feedback as given, every epoch recorded.
fn play_feedback(n: i32, feedback: bool) -> (Realm, Vec<Rec>) {
    let mut set = Settings { grid_n: n, ..Settings::default() };
    set.ground.on = true;
    set.river.on = true;
    set.river.relief_feedback = feedback;
    // the LAGGED coupling (the relief read at the epoch's start), as these probes measured it
    set.river.relief_implicit = false;
    let mut r = Realm::new(world22(), &set).expect("the realm");
    start();
    r.run().expect("the epochs");
    let recs = take();
    assert_eq!(recs.len(), EPOCHS, "one river a epoch");
    (r, recs)
}

#[test]
#[ignore = "PROBE Y: seed 22 N=32: (1) the relief feedback on against off, epoch by epoch; (2) the channel cells whose bed ends on its ground: rock, area, the drop the law needs against the map's (two plays)"]
fn probe_y_feedback_and_beds_on_the_ground_seed_22_n32() {
    let _g = heavy();
    let (on, recs_on) = play_feedback(32, true);
    let (off, recs_off) = play_feedback(32, false);
    let land_relief = |r: &Realm, t: usize| {
        let v: Vec<f64> = (0..r.cols.len()).filter(|&c| r.height[t][r.cols[c].cell] > 0).map(|c| f64::from(r.relief[t][c])).collect();
        (v.len(), v.iter().sum::<f64>() / v.len().max(1) as f64, v.iter().copied().fold(0.0f64, f64::max))
    };
    println!("[probe y] (1) THE RELIEF FEEDBACK, ON | OFF: per epoch land columns, mean and largest relief of the land columns (m), canyons, deepest kept depth (m), mean kept depth of the channel cells (m), CO2 drawn (row)");
    for t in 0..EPOCHS {
        let (a, b) = (&on.rows[t].river, &off.rows[t].river);
        let (na, ma, xa) = land_relief(&on, t);
        let (nb, mb, xb) = land_relief(&off, t);
        let dmean = |recs: &Vec<Rec>| {
            let r = &recs[t];
            let v: Vec<f64> = r.channels().map(|i| f64::from(r.depth_new[i])).collect();
            v.iter().sum::<f64>() / v.len().max(1) as f64
        };
        println!(
            "[probe y] e{t:2}: land {na:4} | {nb:4}; relief mean {ma:7.1} | {mb:7.1} max {xa:6.0} | {xb:6.0}; canyons {:3} | {:3}; deepest {:7.1} | {:7.1}; channel depth mean {:6.2} | {:6.2}",
            a.canyons, b.canyons, a.depth_max_m, b.depth_max_m, dmean(&recs_on), dmean(&recs_off)
        );
    }
    println!("[probe y] the land relief's digest ON {:016x} OFF {:016x}", digest_relief(&on), digest_relief(&off));
    // (2) the beds on the ground, every epoch, the feedback on (the default)
    println!("[probe y] (2) THE BEDS ON THE GROUND (default play): per epoch and rock of the bed, channel cells, those on the ground (kept depth 0), and of those: the median area (km2), the median drop the law needs over one step to cut as fast as its rock rises (uplift / ka, m) and the median drop the map's filled ground gives (m), the share whose needed drop is over the map's");
    for t in [8usize, 12, 16, 20, 23] {
        let r = &recs_on[t];
        for lith in river::LITHS {
            let cells: Vec<usize> = r.channels().filter(|&i| r.strata.of(i).first().map(|s| s.lith) == Some(lith)).collect();
            if cells.is_empty() {
                continue;
            }
            let ong: Vec<usize> = cells.iter().copied().filter(|&i| r.depth_new[i] == 0.0).collect();
            let mut area: Vec<f64> = ong.iter().map(|&i| f64::from(r.area[i])).collect();
            let mut need: Vec<f64> = ong.iter().map(|&i| r.uplift[i] / r.strata.of(i)[0].ka).collect();
            let mut give: Vec<f64> = ong.iter().map(|&i| {
                let d = r.down[i] as usize;
                r.level[i] - if r.height[d] > 0 && !r.skip[d] { r.level[d] } else { 0.0 }
            }).collect();
            let over = ong.iter().filter(|&&i| {
                let d = r.down[i] as usize;
                let g = r.level[i] - if r.height[d] > 0 && !r.skip[d] { r.level[d] } else { 0.0 };
                r.uplift[i] / r.strata.of(i)[0].ka > g
            }).count();
            let med = |v: &mut Vec<f64>| {
                if v.is_empty() { return f64::NAN; }
                v.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                v[v.len() / 2]
            };
            let up_med = {
                let mut u: Vec<f64> = ong.iter().map(|&i| r.uplift[i] * 1.0e6).collect();
                med(&mut u)
            };
            println!(
                "[probe y] e{t:2} {:15}: channel cells {:5}, on the ground {:5} ({:4.1} %); of those: area median {:7.1} km2, rock rise median {up_med:7.1} m/Myr, drop needed median {:8.2} m, drop the map gives median {:7.2} m, needed over the map's {over} ({:4.1} %)",
                lith.label(),
                cells.len(),
                ong.len(),
                100.0 * ong.len() as f64 / cells.len() as f64,
                med(&mut area),
                med(&mut need),
                med(&mut give),
                100.0 * over as f64 / ong.len().max(1) as f64
            );
        }
    }
}

fn digest_relief(r: &Realm) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for row in &r.relief {
        for &x in row {
            h ^= u64::from(x.to_bits());
            h = h.wrapping_mul(0x0100_0000_01b3);
        }
    }
    h
}

/// PROBE Y2: the feedback on against off at `n`, the epoch table and the trace of the three columns whose relief the feedback moves most: relief, strip, the deepest kept depth
/// in the column's window, epoch by epoch.
fn probe_y2(n: i32) {
    let _g = heavy();
    let (on, recs_on) = play_feedback(n, true);
    let (off, _recs_off) = play_feedback(n, false);
    let radius = on.set.relief_radius_km;
    let w = W as usize;
    let win_depth = |r: &Realm, t: usize, c: usize| -> f64 {
        let cell = r.cols[c].cell;
        river::window_cells(w, H as usize, cell, radius).into_iter().map(|j| f64::from(r.river_d_kept[t][j])).fold(0.0f64, f64::max)
    };
    for t in 0..EPOCHS {
        let (a, b) = (&on.rows[t].river, &off.rows[t].river);
        let lr = |r: &Realm| {
            let v: Vec<f64> = (0..r.cols.len()).filter(|&c| r.height[t][r.cols[c].cell] > 0).map(|c| f64::from(r.relief[t][c])).collect();
            (v.len(), v.iter().sum::<f64>() / v.len().max(1) as f64, v.iter().copied().fold(0.0f64, f64::max))
        };
        let ((na, ma, xa), (nb, mb, xb)) = (lr(&on), lr(&off));
        let strip = |r: &Realm| (0..r.cols.len()).filter(|&c| r.height[t][r.cols[c].cell] > 0).map(|c| r.iso_path(c, t).total_m).sum::<f64>();
        let rec = &recs_on[t];
        let dm: Vec<f64> = rec.channels().map(|i| f64::from(rec.depth_new[i])).collect();
        println!(
            "[probe y2 n{n}] e{t:2}: land {na:4} | {nb:4}; relief mean {ma:7.1} | {mb:7.1} max {xa:6.0} | {xb:6.0}; strip summed over land columns {:9.0} | {:9.0} m; canyons {:3} | {:3}; deepest {:7.1} | {:7.1}; channel depth mean {:6.2}",
            strip(&on), strip(&off), a.canyons, b.canyons, a.depth_max_m, b.depth_max_m, dm.iter().sum::<f64>() / dm.len().max(1) as f64
        );
    }
    println!("[probe y2 n{n}] the strip's ring: feedback on (lagged) {:.4}, off {:.4}", strip_ring(&on), strip_ring(&off));
    // the three columns the feedback moves most (summed |relief on - off| over the epochs both have it as land)
    let mut moved: Vec<(f64, usize)> = (0..on.cols.len())
        .map(|c| ((0..EPOCHS).map(|t| (f64::from(on.relief[t][c]) - f64::from(off.relief[t][c])).abs()).sum::<f64>(), c))
        .collect();
    moved.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal));
    for &(_, c) in moved.iter().take(3) {
        println!("[probe y2 n{n}] column {c} at cell ({},{}): epoch: relief on | off (m), strip on | off (m), deepest kept depth in its window read at the epoch's start (on), m", on.cols[c].cell % w, on.cols[c].cell / w);
        for t in 0..EPOCHS {
            println!(
                "[probe y2 n{n}]   e{t:2}: {:6.0} | {:6.0}; {:7.1} | {:7.1}; {:7.1}",
                on.relief[t][c], off.relief[t][c], on.iso_path(c, t).total_m, off.iso_path(c, t).total_m, win_depth(&on, t, c)
            );
        }
    }
}

#[test]
#[ignore = "PROBE Y2: seed 22 N=32, the feedback on against off with the column traces (two plays, about two minutes)"]
fn probe_y2_feedback_trace_seed_22_n32() {
    probe_y2(32);
}

#[test]
#[ignore = "PROBE Y2: seed 22 N=8, the feedback on against off with the column traces (two plays, about half an hour, alone)"]
fn probe_y2_feedback_trace_seed_22_n8() {
    probe_y2(8);
}

/// PROBE Y3: the implicit coupling (`river::Set::relief_implicit`) at `n`: the epoch table (as Y2's), the solves and the residual of every epoch, and the trace of `cols`.
fn probe_y3(n: i32, cols: &[usize]) {
    let _g = heavy();
    let mut set = Settings { grid_n: n, ..Settings::default() };
    set.ground.on = true;
    set.river.on = true;
    set.river.relief_implicit = true;
    let mut r = Realm::new(world22(), &set).expect("the realm");
    start();
    let clock = std::time::Instant::now();
    let cpu0 = cpu_secs();
    r.run().expect("the epochs");
    let (secs, cpu) = (clock.elapsed().as_secs_f64(), cpu_secs() - cpu0);
    let recs = take();
    assert_eq!(recs.len(), EPOCHS, "one river record an epoch: the solves before the last are dropped");
    println!("[probe y3 n{n}] played in {secs:.0} s, {cpu:.0} CPU-s; the book exact on every row: {}; the strip's ring {:.4}", r.rows.iter().all(|x| x.book_ok && x.th_book_ok), strip_ring(&r));
    let w = W as usize;
    for t in 0..EPOCHS {
        let a = &r.rows[t].river;
        let v: Vec<f64> = (0..r.cols.len()).filter(|&c| r.height[t][r.cols[c].cell] > 0).map(|c| f64::from(r.relief[t][c])).collect();
        let strip: f64 = (0..r.cols.len()).filter(|&c| r.height[t][r.cols[c].cell] > 0).map(|c| r.iso_path(c, t).total_m).sum();
        let rec = &recs[t];
        let dm: Vec<f64> = rec.channels().map(|i| f64::from(rec.depth_new[i])).collect();
        // the relief the play read is the one `river_relief_at` reads again from the kept depths
        let same = (0..r.cols.len()).all(|c| (r.river_relief_at(c, t) as f32 - r.relief[t][c]).abs() < 0.5);
        println!(
            "[probe y3 n{n}] e{t:2}: land {:4}; relief mean {:7.1} max {:6.0}; strip summed over land columns {strip:9.0} m; canyons {:3}; deepest {:7.1}; channel depth mean {:6.2}; solves {:2} (start passes {}), residual {:8.3} m; relief read again the same: {same}",
            v.len(), v.iter().sum::<f64>() / v.len().max(1) as f64, v.iter().copied().fold(0.0f64, f64::max), a.canyons, a.depth_max_m, dm.iter().sum::<f64>() / dm.len().max(1) as f64, a.relief_solves, a.relief_water_passes, a.relief_residual_m
        );
    }
    for t in 0..EPOCHS {
        let a = &r.rows[t].river;
        println!("[probe y3 n{n}] e{t:2} residuals by solve (m): {:?}; columns over the tolerance: {:?}; the last solve's seconds: water start pass {:.2}, rivers {:.2}", a.relief_residuals_m.iter().map(|x| (x * 100.0).round() / 100.0).collect::<Vec<_>>(), a.relief_moving_cells, r.rows[t].one_water.secs, a.secs);
    }
    let radius = r.set.relief_radius_km;
    for &c in cols {
        println!("[probe y3 n{n}] column {c} at cell ({},{}): epoch: relief (m), strip (m), the deepest depth in its window the relief was read with (m)", r.cols[c].cell % w, r.cols[c].cell / w);
        for t in 0..EPOCHS {
            let dw = river::window_cells(w, H as usize, r.cols[c].cell, radius).into_iter().map(|j| f64::from(r.river_d_kept[t][j])).fold(0.0f64, f64::max);
            println!("[probe y3 n{n}]   e{t:2}: {:6.0}; {:7.1}; {:7.1}", r.relief[t][c], r.iso_path(c, t).total_m, dw);
        }
    }
}

#[test]
#[ignore = "PROBE Y3: seed 22 N=32, the implicit coupling (one play)"]
fn probe_y3_implicit_coupling_seed_22_n32() {
    probe_y3(32, &[16, 24, 34]);
}

#[test]
#[ignore = "PROBE Y3: seed 22 N=8, the implicit coupling (one play, alone)"]
fn probe_y3_implicit_coupling_seed_22_n8() {
    probe_y3(8, &[]);
}

/// THE RING of the land's strip over the epochs: over every column and epoch whose column is land in the epoch before, itself and the one after, the sum of how far its
/// strip stands from the mean of its two neighbours' over the sum of its strip (0 for a strip that changes linearly; a strip that swings up and down every other epoch
/// by its own size gives about 1). The lagged coupling's two-epoch cycle shows in it (HANDOFF-FIRST-PRINCIPLES.md "THE CANYON'S RELIEF RINGS").
fn strip_ring(r: &Realm) -> f64 {
    let (mut dev, mut sum) = (0.0f64, 0.0f64);
    for c in 0..r.cols.len() {
        let land = |t: usize| r.height[t][r.cols[c].cell] > 0;
        for t in 1..EPOCHS - 1 {
            if !(land(t - 1) && land(t) && land(t + 1)) {
                continue;
            }
            let (a, b, x) = (r.iso_path(c, t - 1).total_m, r.iso_path(c, t + 1).total_m, r.iso_path(c, t).total_m);
            dev += (x - 0.5 * (a + b)).abs();
            sum += x;
        }
    }
    if sum > 0.0 { dev / sum } else { 0.0 }
}

#[test]
fn n32_the_implicit_coupling_ends_every_epoch_on_the_relief_it_was_made_with() {
    let _g = heavy();
    let mut set = Settings { grid_n: 32, ..Settings::default() };
    set.ground.on = true;
    set.river.on = true;
    set.river.relief_implicit = true;
    let mut r = Realm::new(world22(), &set).expect("the realm");
    start();
    r.run().expect("the epochs");
    let recs = take();
    // one record an epoch: the solves before the last are dropped (`Realm::water_and_rivers`)
    assert_eq!(recs.len(), EPOCHS);
    let tol = f64::from(r.set.river.relief_tol_m);
    for (t, row) in r.rows.iter().enumerate() {
        let rv = &row.river;
        println!("[implicit coupling] e{t:2}: solves {:2}, start passes {}, residual {:.0} m, by solve {:?}", rv.relief_solves, rv.relief_water_passes, rv.relief_residual_m, rv.relief_residuals_m);
        assert!(row.book_ok && row.th_book_ok, "epoch {t}: the book is exact");
        assert!(rv.relief_solves >= 1 && rv.relief_residuals_m.len() == rv.relief_solves as usize, "epoch {t}: one residual a solve");
        // the epoch kept a solve whose start pass was made with the relief it was tested on: the last solve's residual is the row's
        assert_eq!(f64::from(*rv.relief_residuals_m.last().expect("a solve")), rv.relief_residual_m, "epoch {t}");
        assert!(rv.relief_residual_m <= tol, "epoch {t}: the relief read from the depths the epoch ends with is the relief it was made with, within {tol} m: {} m after {} solves", rv.relief_residual_m, rv.relief_solves);
        // the relief the play read is the one read again from the depths it was read with (`river_relief_at`, `river_d_kept`)
        for c in 0..r.cols.len() {
            assert!((r.river_relief_at(c, t) as f32 - r.relief[t][c]).abs() < 0.5, "epoch {t} column {c}: the relief read again from the kept depths");
        }
        // the depths the epoch kept are the solver's from the epoch's own start depths: the record's depths before the step are the epoch's start depths
        if t > 0 {
            assert_eq!(recs[t].depth_prev, recs[t - 1].depth_new, "epoch {t}: the last solve starts from the depths the epoch before ended with");
        }
    }
    println!("[implicit coupling] the strip's ring over the play: {:.4}", strip_ring(&r));
}

#[test]
#[ignore = "PROBE Z: seed 22 N=32, the default play: the shore columns that are land and sea in alternate epochs: elevation, sea level, strip, the beds laid (one play)"]
fn probe_z_the_shore_columns_that_ring_seed_22_n32() {
    let _g = heavy();
    let set = Settings { grid_n: 32, ..Settings::default() };
    let mut r = Realm::new(world22(), &set).expect("the realm");
    r.run().expect("the epochs");
    let land = |c: usize, t: usize| r.height[t][r.cols[c].cell] > 0;
    let flips: Vec<usize> = (0..r.cols.len()).filter(|&c| (1..EPOCHS).filter(|&t| land(c, t) != land(c, t - 1)).count() >= 6).collect();
    println!("[probe z] columns whose land and sea change at least six times: {flips:?} of {}", r.cols.len());
    for &c in &flips {
        println!("[probe z] column {c} at cell ({},{}), crust {:?}: epoch: elevation (m, the column's), height of its cell (m), sea level (m), strip (m), relief (m)", r.cols[c].cell % W as usize, r.cols[c].cell / W as usize, r.cols[c].crust);
        for t in 0..=EPOCHS {
            let strip = if t < EPOCHS && land(c, t) { r.iso_path(c, t).total_m } else { 0.0 };
            let rel = if t < EPOCHS { r.relief[t][c] } else { 0.0 };
            println!("[probe z]   e{t:2}: {:8.1} {:6} {:8.1} {:8.1} {:6.0}", r.elev[t][c], r.height[t][r.cols[c].cell], r.sea_level_m[t], strip, rel);
        }
    }
}
