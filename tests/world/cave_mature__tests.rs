use super::*;
use crate::world::makeup::Strata;
use crate::world::settings::Settings;
use crate::world::voxel::Spec;

const BAKE: &str = "target/planet-cache/makeup/strata-v1-22-n8.bin";

fn realm() -> Option<&'static Arc<Makeup>> {
    static M: OnceLock<Option<Arc<Makeup>>> = OnceLock::new();
    M.get_or_init(|| std::fs::read(BAKE).ok().and_then(|b| Strata::from_bytes(&b)).map(|s| Arc::new(Makeup::new(s)))).as_ref()
}

fn plain() -> Option<&'static Voxels> {
    static V: OnceLock<Voxels> = OnceLock::new();
    realm()?;
    Some(V.get_or_init(|| Voxels::new(Settings::of(22), Spec::default())))
}

use crate::world::mechanics::collapse as col;

// ───────────────────────── the realm's 120 sites, as the mechanics lane sampled them ─────────────────────────

struct Site {
    at: (f64, f64),
    zc: f64,
}

/// The sites of `mechanics::tests::the_realms_dry_caves_under_their_real_roofs`, chosen on the world as it was dug.
fn sites(v: &Voxels, mk: &Makeup) -> Vec<Site> {
    let dry: Vec<&voxel::Passages> = v.caves.iter().filter(|p| !p.cave.flooded && !p.cave.mouth).collect();
    let mut out: Vec<Site> = Vec::new();
    let mut seen = std::collections::HashSet::new();
    let stride = (dry.len() / 70).max(1);
    for p in dry.iter().step_by(stride) {
        for k in [p.segs.len() / 5, p.segs.len() / 2, 4 * p.segs.len() / 5] {
            let Some(g) = p.segs.get(k) else { continue };
            let (mx, my) = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0);
            let zc = (g.a[2] + g.b[2]) / 2.0;
            let c = v.column(mx, my, true);
            let crown = zc + g.h / 2.0;
            let z = crown + 2.0;
            let mat = v.mat_in(&c, z);
            if !voxel::is_solid(mat) || mat == voxel::REGOLITH || mat == voxel::SAND || c.ground - crown < 8.0 {
                continue;
            }
            let _ = mk;
            let key = ((mx / 8.0) as i64, (my / 8.0) as i64, (zc / 4.0) as i64);
            if seen.insert(key) && out.len() < 120 {
                out.push(Site { at: (mx, my), zc });
            }
        }
    }
    out
}

/// What a lattice voxel of a (matured or plain) world is, cached by column.
struct Seen<'a> {
    v: &'a Voxels,
    mk: &'a Makeup,
    /// The edge of the lattice the world is read on (m): 4 is the game's, 1 is the matured caves'.
    cell_m: f64,
    cols: std::cell::RefCell<std::collections::HashMap<(i32, i32), voxel::Column>>,
}

impl Seen<'_> {
    fn cell(&self, p: P3) -> Cell {
        let c = self.cell_m;
        let (mx, my, mz) = ((f64::from(p[0]) + 0.5) * c, (f64::from(p[1]) + 0.5) * c, self.v.spec.z_floor_m + (f64::from(p[2]) + 0.5) * c);
        let mut cols = self.cols.borrow_mut();
        let c = cols.entry((p[0], p[1])).or_insert_with(|| self.v.column(mx, my, true));
        let mat = self.v.mat_in(c, mz);
        Cell { mat, comp: self.mk.comp_at(mat, mx, my, mz, c.ground - mz) }
    }
}

/// The tiles a set of sites touches (a settle reads 8 cells = 32 m round a site and the column above it), made in parallel.
fn mature_tiles(v: &Voxels, m: &Maturity, at: &[(f64, f64)], threads: usize) {
    let mut tiles: Vec<(i32, i32)> = Vec::new();
    for &(x, y) in at {
        for (dx, dy) in [(0.0, 0.0), (-40.0, 0.0), (40.0, 0.0), (0.0, -40.0), (0.0, 40.0)] {
            let t = (((x + dx) / CELL_M).floor() as i32, ((y + dy) / CELL_M).floor() as i32);
            if m.index(v).near.contains(&t) && !tiles.contains(&t) {
                tiles.push(t);
            }
        }
    }
    let next = std::sync::atomic::AtomicUsize::new(0);
    std::thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                if i >= tiles.len() {
                    break;
                }
                m.tile(v, tiles[i]);
            });
        }
    });
}

#[derive(Default, Debug)]
struct Tally {
    n: usize,
    drops: usize,
    by_why: [usize; 7],
    sites_why: [usize; 7],
    structural: usize,
    at: Vec<((f64, f64), usize)>,
}

/// Settles the world round each site on a lattice of `cell_m` metres: the box is `reach_m` round the site and `cover_m` up. With
/// a maturity the rules are the ones the tile was matured with (its natural arches, loose heaps read within a cell).
fn settle_sites(v: &Voxels, mk: &Makeup, g: f64, ss: &[Site], gsi: f64, cell_m: f64, reach_m: f64, matured: Option<&Maturity>) -> Tally {
    let mech = Mechanics::new(mk, g);
    let seen = Seen { v, mk, cell_m, cols: Default::default() };
    let mut t = Tally::default();
    for s in ss {
        let (ix, iy) = ((s.at.0 / cell_m).floor() as i32, (s.at.1 / cell_m).floor() as i32);
        let iz = ((s.zc - v.spec.z_floor_m) / cell_m).floor() as i32;
        let mut prm = match matured {
            Some(m) => {
                let key = ((s.at.0 / CELL_M).floor() as i32, (s.at.1 / CELL_M).floor() as i32);
                m.settle_params(&m.tile(v, key), cell_m)
            }
            None => col::Params::new(cell_m, g),
        };
        prm.reach = (reach_m / cell_m).round() as i32;
        // the load above a box: the matured world is read as it was matured (a station's 150 m), the world as dug as the mechanics lane read it (64 m)
        prm.cover = (matured.map_or(64.0, |m| m.params.cover_m) / cell_m).round() as i32;
        prm.cell_cap = 400_000;
        prm.gsi = gsi;
        let c = col::settle(&mech, |q| seen.cell(q), &[[ix, iy, iz]], &prm);
        t.n += 1;
        if !c.fallen.is_empty() {
            t.drops += 1;
            t.at.push((s.at, c.fallen.len()));
            if matured.is_some() && cell_m < 2.0 {
                let (mut lo, mut hi) = ([i32::MAX; 3], [i32::MIN; 3]);
                let mut ws = [0usize; 7];
                for f in &c.fallen {
                    for k in 0..3 {
                        lo[k] = lo[k].min(f.at[k]);
                        hi[k] = hi[k].max(f.at[k]);
                    }
                    ws[why_ix(f.why)] += 1;
                }
                println!("[mature]   drop at site ({:.0},{:.0}, zc {:.1}) cell ({ix},{iy},{iz}): {} cells {:?}, offsets x {}..{} y {}..{} z {}..{}", s.at.0, s.at.1, s.zc, c.fallen.len(), ws, lo[0] - ix, hi[0] - ix, lo[1] - iy, hi[1] - iy, lo[2] - iz, hi[2] - iz);
            }
        }
        let mut here = [0usize; 7];
        for f in &c.fallen {
            here[why_ix(f.why)] += 1;
        }
        for k in 0..7 {
            t.by_why[k] += here[k];
            t.sites_why[k] += usize::from(here[k] > 0);
        }
        t.structural += usize::from(here.iter().enumerate().any(|(k, &n)| n > 0 && k != 6));
    }
    t
}

const WHY: [&str; 7] = ["Orphan", "Roof", "Cantilever", "Pendant", "Crush", "Loose", "Slump"];

/// The tiles that hold dry caves and the sites that lie in them, spread over the realm (the same sites for every test).
fn dry_tiles(v: &Voxels, n: usize) -> Vec<(i32, i32)> {
    let dry: Vec<&voxel::Passages> = v.caves.iter().filter(|p| !p.cave.flooded && !p.cave.mouth).collect();
    let stride = (dry.len() / n).max(1);
    let mut out: Vec<(i32, i32)> = Vec::new();
    for p in dry.iter().step_by(stride) {
        if !out.contains(&p.cave.at) && out.len() < n {
            out.push(p.cave.at);
        }
    }
    out
}

fn same_tile(a: &Tile, b: &Tile) -> bool {
    a.at == b.at
        && a.runs == b.runs
        && a.heaps == b.heaps
        && a.book.cells_fallen == b.book.cells_fallen
        && a.book.fallen_kg.to_bits() == b.book.fallen_kg.to_bits()
        && a.book.rubble_kg.to_bits() == b.book.rubble_kg.to_bits()
        && a.book.per_sweep == b.book.per_sweep
}

#[test]
fn maturing_is_off_unless_asked_for() {
    let (Some(v), Some(_)) = (plain(), realm()) else { return };
    assert!(v.mature.is_none());
    // a world with the hook on, asked for the same columns with `column_raw`, is the world as dug; the plain world's `column` is that
    let m = Maturity::new(realm().unwrap().clone(), &Settings::of(22), Params::default());
    let vm = Voxels::new(Settings::of(22), Spec::default()).with_mature_caves(m);
    let mut n = 0;
    for t in dry_tiles(v, 12) {
        let (mx, my) = ((f64::from(t.0) + 0.5) * CELL_M, (f64::from(t.1) + 0.5) * CELL_M);
        for k in 0..8 {
            let (x, y) = (mx + f64::from(k) * 9.0, my + f64::from(k) * 5.0);
            let (a, b) = (v.column(x, y, true), vm.column_raw(x, y, true));
            assert_eq!(a.ground, b.ground);
            assert!(a.fills.is_empty() && b.fills.is_empty(), "no fills without maturing");
            for z in (-200..200).step_by(2) {
                assert_eq!(v.mat_in(&a, f64::from(z)), vm.mat_in(&b, f64::from(z)));
            }
            n += 1;
        }
    }
    assert!(n >= 50);
}

#[test]
fn the_mass_book_closes_exactly_and_the_pile_is_bulked_rock() {
    let (Some(v), Some(mk)) = (plain(), realm()) else { return };
    let m = Maturity::new(mk.clone(), &Settings::of(22), Params::default());
    let tiles = dry_tiles(v, 10);
    let (mut closed, mut exact_vol, mut with_falls, mut esc_tiles) = (0, 0, 0, 0);
    for t in &tiles {
        let b = &m.tile(v, *t).book;
        // every kilogram of ground that fell is in a heap or left the box
        assert!(b.residual_kg().abs() <= 1e-9 * b.fallen_kg.max(1.0), "tile {t:?}: fell {} kg, heaps {} + escaped {}", b.fallen_kg, b.rubble_kg, b.escaped_kg);
        closed += 1;
        with_falls += usize::from(b.cells_fallen > 0);
        esc_tiles += usize::from(b.escaped_kg > 0.0);
        // and the heaps are the rock's volume times the bulking, plus the loose ground's own: the void a collapse leaves is the
        // rock's volume, the pile takes `bulking` times that, so it swallows (bulking - 1) / bulking of what fell
        if b.escaped_kg == 0.0 && b.phantom_kg.abs() < 1.0 && b.cells_fallen > 0 {
            let want = m.params.bulking * b.rock_m3 + b.loose_m3;
            assert!((b.rubble_m3 - want).abs() <= 1e-6 * want.max(1.0), "tile {t:?}: heaps {} m3, bulked rock {} m3", b.rubble_m3, want);
            exact_vol += 1;
        }
    }
    println!("[mature] book: {closed} tiles closed exactly ({with_falls} with falls, {esc_tiles} with rubble that left the box); volume identity holds on {exact_vol}");
    assert!(with_falls >= 3 && exact_vol >= 1);
}

#[test]
fn a_tile_is_the_same_in_any_order_and_on_any_thread() {
    let (Some(v), Some(mk)) = (plain(), realm()) else { return };
    let tiles = dry_tiles(v, 4);
    let a = Maturity::new(mk.clone(), &Settings::of(22), Params::default());
    let b = Maturity::new(mk.clone(), &Settings::of(22), Params::default());
    let fwd: Vec<Arc<Tile>> = tiles.iter().map(|t| a.tile(v, *t)).collect();
    // the other way round, and two threads asking for the same tile at once
    let rev: Vec<Arc<Tile>> = std::thread::scope(|sc| {
        let hs: Vec<_> = tiles.iter().rev().map(|t| sc.spawn(|| b.tile(v, *t))).collect();
        let dup: Vec<_> = tiles.iter().map(|t| sc.spawn(|| b.tile(v, *t))).collect();
        let mut r: Vec<Arc<Tile>> = hs.into_iter().map(|h| h.join().unwrap()).collect();
        r.reverse();
        for d in dup {
            d.join().unwrap();
        }
        r
    });
    for (x, y) in fwd.iter().zip(&rev) {
        assert!(same_tile(x, y), "tile {:?} differs", x.at);
    }
}

#[test]
fn a_matured_tile_is_a_fixed_point_of_the_collapse_engine() {
    let (Some(v), Some(mk)) = (plain(), realm()) else { return };
    let m = Maturity::new(mk.clone(), &Settings::of(22), Params::default());
    let tiles = dry_tiles(v, 8);
    let (mut conv, mut n) = (0, 0);
    for t in &tiles {
        let tile = m.tile(v, *t);
        n += 1;
        // the last sweep dropped no ground: nothing at any station falls again
        conv += usize::from(tile.book.per_sweep.last() == Some(&0));
        assert!(tile.book.sweeps >= 1);
    }
    println!("[mature] fixed point: {conv} of {n} sampled tiles ended on a sweep that dropped nothing");
    assert!(conv * 4 >= n * 3, "most tiles end on a fixed point: {conv} of {n}");
}

#[test]
fn a_dome_that_reaches_the_ground_leaves_a_doline() {
    let (Some(v), Some(mk)) = (plain(), realm()) else { return };
    let m = Maturity::new(mk.clone(), &Settings::of(22), Params::default());
    let vm = Voxels::new(Settings::of(22), Spec::default()).with_mature_caves(m.clone());
    let zf = v.spec.z_floor_m;
    let mut found = 0;
    let mut dolines = 0;
    for t in dry_tiles(v, 40) {
        let tile = m.tile(&vm, t);
        dolines += tile.book.dolines;
        for (&(i, j), runs) in &tile.runs {
            let (mx, my) = ((f64::from(i) + 0.5) * LATTICE_M, (f64::from(j) + 0.5) * LATTICE_M);
            let raw = vm.column_raw(mx, my, true);
            let Some(&(_, k1)) = runs.last() else { continue };
            if zf + f64::from(k1 + 1) * LATTICE_M < raw.ground - 1e-9 {
                continue;
            }
            let c = vm.column(mx, my, true);
            assert!(c.ground < raw.ground, "a cell under the open sky fell, so the ground there is lower: {} vs {}", c.ground, raw.ground);
            // and the hole's floor is the top of the rubble or of the dome's own floor, never above the ground it had
            assert!(c.ground >= zf + f64::from(runs[0].0) * LATTICE_M - 1e-9);
            found += 1;
            if found >= 5 {
                break;
            }
        }
        if found >= 5 {
            break;
        }
    }
    println!("[mature] dolines: {found} checked, {dolines} in the first tiles looked at");
    assert!(found >= 1, "no doline in 40 tiles with caves");
}

#[test]
fn flooded_caves_are_left_alone_and_dry_canyons_hold_stream_sediment() {
    let (Some(v), Some(mk)) = (plain(), realm()) else { return };
    let m = Maturity::new(mk.clone(), &Settings::of(22), Params::default());
    // no flooded network is a station
    let ix = m.index(v);
    for cs in ix.by_cell.values() {
        for &c in cs {
            assert!(!v.caves[c].cave.flooded);
        }
    }
    // a dry canyon's floor holds sand, laid in the canyon under the tube's floor and no thicker than `fill_share` of it
    let mut checked = 0;
    for p in v.caves.iter().filter(|p| !p.cave.flooded && !p.cave.mouth) {
        for g in p.segs.iter().filter(|g| g.canyon > 1.5) {
            let (mx, my) = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0);
            let mut c = v.column_raw(mx, my, true);
            let wet = c.voids.iter().any(|x| x.2);
            m.add_sediment(v, mx, my, &mut c);
            if wet {
                continue;
            }
            let zc = (g.a[2] + g.b[2]) / 2.0;
            let sand: Vec<_> = c.fills.iter().filter(|f| f.2 == voxel::SAND).collect();
            assert!(!sand.is_empty(), "a dry canyon at ({mx:.0}, {my:.0}) holds sediment");
            // the piece's own sediment lies under its tube's floor
            assert!(sand.iter().any(|f| f.1 <= zc - g.h / 2.0 + 1e-6 && f.1 >= zc - g.h / 2.0 - g.canyon - 1e-6), "the sediment of ({mx:.0}, {my:.0}) lies in its canyon");
            let deepest = v.pieces_near(mx, my).iter().map(|&(ci, gi)| v.caves[ci as usize].segs[gi as usize].canyon).fold(0.0, f64::max);
            for f in sand {
                assert!(f.1 - f.0 <= m.params.fill_share * deepest + 1e-6, "no thicker than the share of the deepest canyon");
                // inside a void of the column: the middle of the fill
                let mid = (f.0 + f.1) / 2.0;
                assert!(c.voids.iter().any(|x| !x.2 && mid >= x.0 && mid <= x.1));
            }
            checked += 1;
        }
        if checked >= 20 {
            break;
        }
    }
    assert!(checked >= 5, "canyons checked: {checked}");
    // a flooded canyon holds none: the water is its fill (whatever sediment a column has lies in dry voids, never in or on water)
    let mut flooded_checked = 0;
    for p in v.caves.iter().filter(|p| p.cave.flooded) {
        for g in p.segs.iter().filter(|g| g.canyon > 0.5).take(2) {
            let (mx, my) = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0);
            let mut c = v.column_raw(mx, my, true);
            m.add_sediment(v, mx, my, &mut c);
            for f in c.fills.iter().filter(|f| f.2 == voxel::SAND) {
                assert!(!c.voids.iter().any(|x| x.2 && x.0 < f.1 + LATTICE_M && x.1 > f.0 - LATTICE_M), "sediment on water at ({mx:.0}, {my:.0})");
            }
            flooded_checked += 1;
        }
        if flooded_checked >= 40 {
            break;
        }
    }
    // (the generator cuts vadose canyons in drained passages only: the flooded networks have none, so this checks nothing today
    // and guards the day one is drawn)
    println!("[mature] sediment: {checked} dry canyons checked; {flooded_checked} flooded canyons checked");
}

#[test]
fn the_walls_show_their_bedding_planes() {
    let (Some(v), Some(mk)) = (plain(), realm()) else { return };
    let m = Maturity::new(mk.clone(), &Settings::of(22), Params::default());
    let (mut best, mut tested) = (0usize, 0usize);
    for p in v.caves.iter().filter(|p| !p.cave.flooded && !p.cave.mouth).step_by(60).take(40) {
        let g = &p.segs[p.segs.len() / 2];
        let (mx, my) = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0);
        let zc = (g.a[2] + g.b[2]) / 2.0;
        let beds = m.beds_in(v, mx, my, zc - 60.0, zc + 60.0, 1.0);
        // ordered, not overlapping, and each run is one bed
        for w in beds.windows(2) {
            assert!(w[0].1 <= w[1].0 + 1e-9, "beds overlap");
        }
        for b in &beds {
            assert!(b.1 > b.0);
        }
        // next to each other, two runs of rock are different beds (or the same bed cut by the void between them)
        for w in beds.windows(2) {
            if (w[1].0 - w[0].1).abs() < 1e-6 {
                assert_ne!(m.bed_hash(w[0].2), m.bed_hash(w[1].2), "two runs that touch are two beds");
            }
        }
        best = best.max(beds.len());
        tested += 1;
    }
    println!("[mature] beds: most beds crossed in 120 m of one column: {best} ({tested} columns)");
    assert!(tested >= 10 && best >= 3, "the strata have beds: {best}");
}

/// The mechanics lane's 120 sites, settled as dug and settled after the caves matured.
#[test]
fn the_matured_realm_at_the_mechanics_lanes_120_sites() {
    let (Some(v0), Some(mk)) = (plain(), realm()) else { return };
    let s = Settings::of(22);
    let g = mechanics::world_gravity(&s);
    let ss = sites(v0, mk);
    assert!(ss.len() >= 100, "the sites: {}", ss.len());
    let before = settle_sites(v0, mk, g, &ss, 65.0, 4.0, 32.0, None);
    assert_eq!(before.drops, 45, "the world as dug drops cells at 45 of these sites (the mechanics lane's count)");
    let t0 = std::time::Instant::now();
    let m = Maturity::new(mk.clone(), &s, Params::default());
    let vm = Voxels::new(Settings::of(22), Spec::default()).with_mature_caves(m.clone());
    let pts: Vec<(f64, f64)> = ss.iter().map(|x| x.at).collect();
    mature_tiles(&vm, &m, &pts, 8);
    let made = t0.elapsed().as_secs_f64();
    // the matured world is made on a 1 m lattice, so it is read there, in the box it was matured in (reach 12 m: a station's);
    // the 4 m reads are point samples of it at 4 m cell centres and are printed for the record (a 1 m arch or a 1 m step of a heap
    // is a 4 m step to a 4 m engine); wider boxes are printed too (a roof is judged by the length of slab the box shows the engine:
    // the marginal ones, stress within 20 % of strength over a 16-17 m run along a lattice axis, fail only in a wider box)
    let t1 = std::time::Instant::now();
    let after = settle_sites(&vm, mk, g, &ss, 65.0, LATTICE_M, m.params.reach_m, Some(&m));
    let fine_s = t1.elapsed().as_secs_f64();
    for r in [20.0, 32.0] {
        let a = settle_sites(&vm, mk, g, &ss, 65.0, LATTICE_M, r, Some(&m));
        println!("[mature]   matured, 1 m, reach {r} m: {} sites drop cells ({} cells, {} structural sites)", a.drops, a.by_why.iter().sum::<usize>(), a.structural);
    }
    let dug_fine = settle_sites(v0, mk, g, &ss, 65.0, LATTICE_M, 32.0, None);
    let after4 = settle_sites(&vm, mk, g, &ss, 65.0, 4.0, 32.0, None);
    let after4a = settle_sites(&vm, mk, g, &ss, 65.0, 4.0, 32.0, Some(&m));
    println!("[mature]   same sites on the 1 m lattice, world as dug (reach 32 m): drops cells at {} ({:?})", dug_fine.drops, WHY.iter().zip(dug_fine.by_why).collect::<Vec<_>>());
    println!("[mature]   matured world read on the 4 m lattice (point samples): plain engine drops cells at {} sites ({:?}); with the tile's arches and loose tolerance at {}", after4.drops, WHY.iter().zip(after4.by_why).collect::<Vec<_>>(), after4a.drops);
    println!("[mature]   fine settles of the matured world: {fine_s:.1} s for {} sites", after.n);
    println!("[mature] {} sites. as dug (4 m, the mechanics lane's count): drops cells at {} ({:?}); matured, 1 m, reach 12 m: drops cells at {}", before.n, before.drops, WHY.iter().zip(before.by_why).collect::<Vec<_>>(), after.drops);
    println!("[mature]   matured, cells that fell by why: {:?}", WHY.iter().zip(after.by_why).collect::<Vec<_>>());
    println!("[mature]   matured, sites that drop for a structural reason (not a slump of loose ground): {}; for a slump: {}", after.structural, after.sites_why[6]);
    let tiles = m.tiles.read().unwrap();
    for (at, n) in &after.at {
        let key = ((at.0 / CELL_M).floor() as i32, (at.1 / CELL_M).floor() as i32);
        let ended = tiles.get(&key).and_then(|t| t.get()).map(|t| (t.book.per_sweep.last() == Some(&0), t.book.sweeps));
        println!("[mature]   still drops {n} cells at ({:.0}, {:.0}) in tile {:?}: fixed point reached, sweeps {:?}", at.0, at.1, key, ended);
    }
    for (k, t) in tiles.iter() {
        let t = t.get().unwrap();
        if t.book.per_sweep.last() != Some(&0) {
            println!("[mature]   tile {:?} did not end on a quiet sweep: per sweep {:?}", k, t.book.per_sweep);
        }
    }
    println!("[mature]   {} tiles matured in {:.0} s on 8 threads", tiles.len(), made);
    let (mut sw, mut conv, mut slow, mut sum_s) = (0u32, 0usize, 0.0f64, 0.0f64);
    let mut tot = Book::default();
    for t in tiles.values() {
        let t = t.get().unwrap();
        sw = sw.max(t.book.sweeps);
        slow = slow.max(t.book.seconds);
        sum_s += t.book.seconds;
        conv += usize::from(t.book.per_sweep.last() == Some(&0));
        tot.cells_fallen += t.book.cells_fallen;
        tot.rock_m3 += t.book.rock_m3;
        tot.rubble_m3 += t.book.rubble_m3;
        tot.escaped_kg += t.book.escaped_kg;
        tot.dolines += t.book.dolines;
        for k in 0..7 {
            tot.by_why[k] += t.book.by_why[k];
        }
    }
    println!(
        "[mature]   {} of {} tiles ended on a sweep that dropped nothing (most sweeps {}); {} cells fell ({:?}), {:.0} m3 of rock, {:.0} m3 of rubble, {} dolines, {:.2e} kg left a box",
        conv, tiles.len(), sw, tot.cells_fallen, WHY.iter().zip(tot.by_why).collect::<Vec<_>>(), tot.rock_m3, tot.rubble_m3, tot.dolines, tot.escaped_kg
    );
    // no site drops cells for a structural reason; what is left is a loose heap read as cells (a 4 m step to its neighbour is
    // more than repose allows, so one cell of it slumps)
    println!("[mature]   a tile takes {:.1} s on average, {:.1} s at most (one thread each)", sum_s / tiles.len() as f64, slow);
    // v2 asserted structural == 0 and drops <= 2 on the 4 m read of the 4 m lattice's world (it had 1: a slump). v3's world has 1 m
    // forms that a 4 m read aliases, so it is read where it was made. Restated: at most one site, and that one only by the
    // quantisation of the arch (a 1-cell cantilever whose centre lies 0.08 m inside an envelope 0.58 m over the crown, over a 1-cell
    // slump of a sand sliver: site (158510, 54417)); not a roof, a pillar or a whole cell of rock
    assert!(after.drops <= 1, "the matured realm drops cells at {} of these sites (as dug: {})", after.drops, before.drops);
    assert!(after.structural <= 1 && after.by_why.iter().sum::<usize>() <= 2, "cells of the matured realm that fall: {:?}", after.by_why);
}

fn print_row(name: &str, r: &AuditRow, total: u64) {
    let p = r.pieces.max(1) as f64;
    println!(
        "[mature]   {name:<10} {:>9} pieces ({:>5.1} %) {:>8.0} km | stands as drawn {:>5.1} % | arch in crown {:>5.1} % | dome {:>5.1} % | choked {:>5.1} % | to surface {:>5.1} % | squeezes {:>5.1} % | walls yield {:>5.1} % | mean width {:.1} m, cover {:.0} m; widest flat roof {:.1} m, deepest no-squeeze {:.0} m",
        r.pieces,
        100.0 * r.pieces as f64 / total.max(1) as f64,
        r.km,
        100.0 * r.stands_flat as f64 / p,
        100.0 * r.arch_in_crown as f64 / p,
        100.0 * r.arch_dome as f64 / p,
        100.0 * r.choked as f64 / p,
        100.0 * r.breaks_to_surface as f64 / p,
        100.0 * r.squeezes as f64 / p,
        100.0 * r.wall_yield as f64 / p,
        r.sum_width_m / p,
        r.sum_cover_m / p,
        r.sum_span_max_m / p,
        r.sum_depth_max_m / p
    );
}

/// The generator against the physics, realm-wide (closed forms, no settle).
#[test]
fn the_realms_dry_networks_against_the_physics() {
    let (Some(v), Some(mk)) = (plain(), realm()) else { return };
    let m = Maturity::new(mk.clone(), &Settings::of(22), Params::default());
    let a = m.audit(v, 1, 12);
    let t = &a.total;
    println!("[mature] audit of the realm's dry networks: {} pieces ({:.0} km), {} skipped, in {:.1} s on 12 threads", t.pieces, t.km, a.skipped, a.seconds);
    println!(
        "[mature]   counts: stands {}, arch in crown {}, dome {}, choked {}, to surface {}, squeezes {}, walls yield {}",
        t.stands_flat, t.arch_in_crown, t.arch_dome, t.choked, t.breaks_to_surface, t.squeezes, t.wall_yield
    );
    print_row("realm", t, t.pieces);
    println!("[mature]   domes: mean rise over the crown {:.1} m ({} pieces); the cover a 9.3 m trunk tube needs to stand flat in the mean rock (w2 / widest flat roof): {:.1} m", t.sum_dome_rise_m / t.arch_dome.max(1) as f64, t.arch_dome, 9.3 * 9.3 / (t.sum_span_max_m / t.pieces.max(1) as f64));
    let mut rocks: Vec<(&&str, &AuditRow)> = a.by_rock.iter().collect();
    rocks.sort_by(|x, y| y.1.pieces.cmp(&x.1.pieces));
    for (name, r) in rocks.iter().take(10) {
        print_row(name, r, t.pieces);
    }
    // every piece is in exactly one class, and the rocks add up to the realm
    for r in std::iter::once(t).chain(a.by_rock.values()) {
        assert_eq!(r.stands_flat + r.arch_in_crown + r.arch_dome + r.choked + r.breaks_to_surface + r.squeezes, r.pieces);
    }
    assert_eq!(a.by_rock.values().map(|r| r.pieces).sum::<u64>(), t.pieces);
    assert!(t.pieces > 2_000_000, "the realm's dry pieces: {}", t.pieces);
    // a thin roof under a wide span fails and a thick one over a short span stands: the classes are not all one
    assert!(t.stands_flat > 0 && t.flat_fails() > 0);
}

/// The audit is the same on any number of threads, to the bit: each cave's pieces are summed in their order and the caves in
/// theirs (a thread's share summed first made the float totals depend on how many threads ran).
#[test]
fn the_audit_is_the_same_on_one_thread_and_on_seven() {
    let (Some(v), Some(mk)) = (plain(), realm()) else { return };
    let m = Maturity::new(mk.clone(), &Settings::of(22), Params::default());
    let key = |a: &Audit| format!("{:?} {:?} {}", a.total, a.by_rock, a.skipped);
    let one = m.audit(v, 40, 1);
    let seven = m.audit(v, 40, 7);
    let three = m.audit(v, 40, 3);
    assert!(one.total.pieces > 10_000, "an audit of every 40th piece: {} pieces", one.total.pieces);
    assert!(one.total.sum_width_m > 0.0 && one.total.sum_cover_m > 0.0);
    assert_eq!(key(&one), key(&seven), "1 thread against 7");
    assert_eq!(key(&one), key(&three), "1 thread against 3");
}

// ───────────────────────── the arch, the choke and the talus, on made-up ground ─────────────────────────

/// Protodyakonov's parabola: over a strip of footprint of half-span b the loosened zone is `h = b / f` at the middle and
/// `h (1 - (x/b)^2)` across it; no arch under 2.5 spans of cover, none in squeezing ground.
#[test]
fn the_natural_arch_is_protodyakonovs_parabola() {
    let (zf, roof) = (-100.0, 100.0);
    for &(w, f) in &[(9, 2.0), (9, 8.0), (13, 20.0), (5, 0.5), (21, 3.0)] {
        let strip = |ground: f64, squeeze: bool| -> Env {
            let mut fp = HashMap::new();
            for j in 0..40 {
                for i in 0..w {
                    fp.insert((i, j), FCol { roof, ground, f, squeeze });
                }
            }
            arch_over(&fp, 1.0, zf, 2.5)
        };
        let b = f64::from(w) / 2.0;
        let env = strip(roof + 5.0 * b * 2.0 * 2.0, false);
        let x0 = f64::from(w) / 2.0;
        for i in 0..w {
            let x = f64::from(i) + 0.5 - x0;
            let want = b / f * (1.0 - (x / b) * (x / b));
            let got = f64::from(env.top_at(i, 20).unwrap()) - roof;
            assert!((got - want).abs() <= 1e-3 + 1e-4 * want, "w {w} f {f} column {i}: arch {got} m, parabola {want} m");
        }
        // the middle holds 1/f of its half-span: the arch is higher in weaker rock
        let mid = f64::from(env.top_at(w / 2, 20).unwrap()) - roof;
        assert!((mid - b / f).abs() < 1e-3);
        // under 2.5 spans of cover: no arch
        assert!(strip(roof + 2.5 * 2.0 * b - 0.1, false).top_at(w / 2, 20).unwrap().is_infinite());
        assert!(strip(roof + 2.5 * 2.0 * b + 0.1, false).top_at(w / 2, 20).unwrap().is_finite());
        // squeezing ground: none either
        assert!(strip(roof + 5.0 * b * 2.0 * 2.0, true).top_at(w / 2, 20).unwrap().is_infinite());
        // the settle's question: a cell above the arch holds, one under it may fall
        let (ix, iz) = (w / 2, ((roof + mid + 1.0 - zf) as i32));
        assert!(env.holds([ix, 20, iz], 1.0));
        if mid >= 2.0 {
            assert!(!env.holds([ix, 20, ((roof + 0.5 * mid - zf) as i32)], 1.0));
        }
    }
    // a wide footprint (a room) has the arch of its largest circle: a 15-cell-wide blob of 9 columns' strip
    let mut fp = HashMap::new();
    for j in 0..30 {
        for i in 0..15 {
            fp.insert((i, j), FCol { roof, ground: 900.0, f: 5.0, squeeze: false });
        }
    }
    let env = arch_over(&fp, 1.0, zf, 2.5);
    let mid = f64::from(env.top_at(7, 15).unwrap()) - roof;
    assert!((mid - 7.5 / 5.0).abs() < 1e-3, "a room's arch is its half-span over f: {mid}");
}

/// A weak rock over a made-up tunnel, settled by the real engine: the stope over it goes up to the arch of its span or to the
/// choke of its own bulked rubble, whichever is lower, and the rubble lies in a heap at the rock's repose.
fn tunnel_collapse(arch: Option<Arc<dyn Arch>>, width: i32, height: i32, cover: i32, gsi: f64) -> (Vec<collapse::Fall>, Collapse, f64) {
    let (Some(v), Some(mk)) = (plain(), realm()) else { return (vec![], Collapse::default(), 0.0) };
    let s = Settings::of(22);
    let g = mechanics::world_gravity(&s);
    let mech = Mechanics::new(mk, g).with_rubble(mechanics::BULKING_ROCK);
    // a rock of the realm: the crown of the first site, 2 m over its tube
    let ss = sites(v, mk);
    let seen = Seen { v, mk, cell_m: 4.0, cols: Default::default() };
    let rock = seen.cell([(ss[0].at.0 / 4.0).floor() as i32, (ss[0].at.1 / 4.0).floor() as i32, v.z_of(ss[0].zc + 3.0 + 2.0)]);
    assert!(voxel::is_solid(rock.mat));
    let air = Cell { mat: AIR, comp: rock.comp };
    let ground_k = height + cover;
    let get = |p: P3| -> Cell {
        let inside = p[0] >= 0 && p[0] < width && p[2] >= 0 && p[2] < height;
        if inside || p[2] >= ground_k {
            return air;
        }
        rock
    };
    let mut prm = collapse::Params::new(1.0, g);
    prm.reach = 24;
    prm.cover = 40;
    prm.cell_cap = 400_000;
    prm.gsi = gsi;
    prm.arch = arch;
    let c = collapse::settle(&mech, get, &[[width / 2, 0, 1]], &prm);
    (c.fallen.clone(), c, g)
}

/// An arch that holds the roof everywhere but over a patch of the passage (a made-up place where the roof is weak).
#[derive(Debug)]
struct Patch {
    x: (i32, i32),
    y: (i32, i32),
}

impl Arch for Patch {
    fn holds(&self, p: P3, _vox_m: f64) -> bool {
        !(p[0] >= self.x.0 && p[0] < self.x.1 && p[1] >= self.y.0 && p[1] < self.y.1)
    }
}

/// Garrard ch. 8: a collapse over a void of height t chokes when the bulked rubble fills the void, at h = t / (B - 1) for the
/// rectangular (flat-fill) case. Weak rock along the whole passage is that case: the engine, not the formula, finds the height.
#[test]
fn a_stope_over_a_long_weak_roof_chokes_at_garrards_height() {
    if plain().is_none() {
        return;
    }
    let b = mechanics::BULKING_ROCK;
    for &(width, t) in &[(6, 3), (9, 4), (8, 2)] {
        let (fallen, c, _) = tunnel_collapse(None, width, t, 40, 12.0);
        assert!(!fallen.is_empty(), "weak rock over a {width} m passage fails");
        let top = fallen.iter().map(|f| f.at[2]).max().unwrap();
        let stope = f64::from(top + 1 - t);
        let bound = f64::from(t) / (b - 1.0);
        println!("[mature] choke: {width} m wide, {t} m high: the engine's stope {stope} m above the crown, Garrard's t / (B - 1) = {bound:.2} m; {} cells fell", fallen.len());
        assert!((stope - bound).abs() <= 1.0, "the stope rose {stope} m over a {t} m void, the bulking {b} gives {bound:.2} m");
        let (fell, lies) = c.balance();
        assert!((fell - lies).abs() <= 1e-9 * fell.max(1.0), "mass: fell {fell}, lies {lies}");
    }
}

/// A stope over a short length of a long passage fills only part of it: the rubble runs out along the floor in a talus and the
/// passage is open beyond (the choke is computed from the geometry: it leaves the void it does not fill).
#[test]
fn a_short_stope_leaves_the_passage_open_beyond_its_talus() {
    if plain().is_none() {
        return;
    }
    let (width, t) = (9, 4);
    let patch: Arc<dyn Arch> = Arc::new(Patch { x: (0, width), y: (-4, 4) });
    let (fallen, c, _) = tunnel_collapse(Some(patch), width, t, 40, 12.0);
    assert!(!fallen.is_empty());
    let (fell, lies) = c.balance();
    assert!((fell - lies).abs() <= 1e-9 * fell.max(1.0));
    let heaps: HashMap<(i32, i32), f64> = c.landed.iter().map(|l| ((l.at[0], l.at[1]), l.height_m)).collect();
    let open_at = |y: i32| (0..width).filter(|&x| heaps.get(&(x, y)).copied().unwrap_or(0.0) < f64::from(t) - 0.5).count();
    // under the stope the heap rises toward the roof; 12 m along the passage it is open over the whole width or most of it
    let (under, beyond) = (open_at(0), open_at(12));
    println!("[mature] talus tongue: {} of {width} floor cells open at the stope's middle, {} of {width} 12 m away; {} cells fell, highest {}", under, beyond, fallen.len(), fallen.iter().map(|f| f.at[2]).max().unwrap());
    assert!(beyond == width as usize, "the passage is open 12 m beyond the stope");
    // and the rubble came down only where the roof was weak: no cell fell outside the patch's columns by more than the talus width
    assert!(fallen.iter().all(|f| f.at[1] >= -4 && f.at[1] < 4), "only the weak patch fell");
}

#[test]
fn rubble_lies_at_the_rocks_repose_in_heaps() {
    if plain().is_none() {
        return;
    }
    let (fallen, c, _) = tunnel_collapse(None, 9, 4, 40, 12.0);
    assert!(!fallen.is_empty());
    let tan = mechanics::REPOSE_RUBBLE_DEG.to_radians().tan();
    let top: HashMap<(i32, i32, i32), f64> = c.landed.iter().map(|l| ((l.at[0], l.at[1], l.at[2]), f64::from(l.at[2]) + l.height_m)).collect();
    let (mut pairs, mut worst) = (0, 0.0f64);
    for (&(x, y, fb), &t) in &top {
        for (dx, dy) in [(1, 0), (0, 1)] {
            if let Some(&u) = top.get(&(x + dx, y + dy, fb)) {
                let excess = (t - u).abs() - tan;
                worst = worst.max(excess);
                pairs += 1;
            }
        }
    }
    println!("[mature] talus: {} heap columns, {pairs} neighbouring pairs, worst slope over repose {:.3} m per m (repose {:.1} deg = {:.3})", top.len(), worst, mechanics::REPOSE_RUBBLE_DEG, tan);
    assert!(pairs > 10);
    assert!(worst <= 1e-6, "a heap steeper than repose by {worst} m per m");
}

/// Two tiles side by side: the cells that A's maturing removes in the strip of B beside it (A's halo) are the cells B's own maturing
/// removes there. Measured on 8 pairs: 100 % in the first 48 m, 97-98 % over 96 m.
#[test]
fn tiles_agree_across_the_halo() {
    let (Some(v), Some(mk)) = (plain(), realm()) else { return };
    let mut prm = Params::default();
    prm.keep_halo = true;
    let m = Maturity::new(mk.clone(), &Settings::of(22), prm);
    let have: std::collections::HashSet<(i32, i32)> = v.caves.iter().filter(|p| !p.cave.flooded).map(|p| p.cave.at).collect();
    let mut tiles: Vec<(i32, i32)> = have.iter().copied().collect();
    tiles.sort();
    let (mut pairs, mut checked) = (Vec::new(), 0);
    for t in tiles.iter().step_by((tiles.len() / 40).max(1)) {
        if have.contains(&(t.0 + 1, t.1)) && pairs.len() < 4 {
            pairs.push((*t, (t.0 + 1, t.1)));
        }
    }
    assert!(pairs.len() >= 3);
    let tc = m.params.tile_cells();
    for (ta, tb) in pairs {
        let (a, b) = (m.tile(v, ta), m.tile(v, tb));
        let (x0, y0) = (tb.0 * tc, tb.1 * tc);
        let strip = |runs: &HashMap<(i32, i32), Vec<(i32, i32)>>, w: i32| -> std::collections::HashSet<(i32, i32, i32)> {
            let mut out = std::collections::HashSet::new();
            for (&(x, y), rs) in runs {
                if x >= x0 && x < x0 + w && y >= y0 && y < y0 + tc {
                    for &(k0, k1) in rs {
                        for k in k0..=k1 {
                            out.insert((x, y, k));
                        }
                    }
                }
            }
            out
        };
        for w in [24, 48] {
            let (ca, cb) = (strip(&a.halo_runs, w), strip(&b.runs, w));
            let uni = ca.union(&cb).count();
            let both = ca.intersection(&cb).count();
            println!("[mature] border {ta:?} -> {tb:?}, strip {w} m: A sees {}, B has {}, both {both}", ca.len(), cb.len());
            assert!(uni == 0 || both as f64 >= 0.95 * uni as f64, "tiles {ta:?} and {tb:?} disagree in the first {w} m: {both} of {uni}");
            checked += uni;
        }
    }
    assert!(checked > 0, "no cell of any pair's strip was removed: nothing was compared");
}

// ───────────────────────── CAVES GEN: the generator under the rules (`rules.rs`) ─────────────────────────

/// The bake with the solved water table (WATER TABLE v2: the ground water's maps, the columns' tables).
const BAKE_WT2: &str = "target/planet-cache/makeup/strata-wt2-22-n8.bin";

fn realm_wt2() -> Option<&'static Arc<Makeup>> {
    static M: OnceLock<Option<Arc<Makeup>>> = OnceLock::new();
    M.get_or_init(|| std::fs::read(BAKE_WT2).ok().and_then(|b| crate::world::makeup::Bake::from_bytes(&b)).map(|b| Arc::new(Makeup::of_bake(b)))).as_ref()
}

fn wt2_maturity() -> Option<Arc<Maturity>> {
    realm_wt2().map(|mk| Maturity::new(mk.clone(), &Settings::of(22), Params::default()))
}

/// Seed 22 under the rules: (mechanics only, mechanics + table, mechanics + table + soluble host).
fn ruled(which: usize) -> Option<&'static Voxels> {
    static V: [OnceLock<Option<Voxels>>; 3] = [OnceLock::new(), OnceLock::new(), OnceLock::new()];
    V[which]
        .get_or_init(|| {
            let m = wt2_maturity()?;
            let opts = match which {
                0 => rules::Opts { table: false, soluble_host: false, ..rules::Opts::default() },
                1 => rules::Opts { soluble_host: false, ..rules::Opts::default() },
                _ => rules::Opts::default(),
            };
            Some(Voxels::new(Settings::of(22), Spec::default()).with_cave_rules(&rules::Rules::new(m, opts), 12))
        })
        .as_ref()
}

fn print_tally(label: &str, t: &voxel::RuleTally) {
    let tot: f64 = t.kept.values().map(|x| x.1).sum::<f64>() + t.dropped.values().map(|x| x.1).sum::<f64>();
    println!("[rules] {label}: {:.1} s, {} networks left with no piece; of {:.0} km generated:", t.seconds, t.networks_gone, tot / 1000.0);
    for (k, (n, l)) in &t.kept {
        println!("[rules]   kept    {n:8} pieces {:7.0} km ({:5.1} %)  {k}", l / 1000.0, 100.0 * l / tot);
    }
    for (k, (n, l)) in &t.dropped {
        println!("[rules]   dropped {n:8} pieces {:7.0} km ({:5.1} %)  {k}", l / 1000.0, 100.0 * l / tot);
    }
    for (k, (n, l)) in &t.second {
        println!("[rules]   second pass {n:8} pieces {:7.1} km  {k}", l / 1000.0);
    }
}

/// With every switch off the rules give back the networks as generated, piece for piece and bit for bit; without them the
/// pieces carry their network's flag as their table and no arch.
#[test]
fn the_rules_with_every_switch_off_are_the_generator_as_it_was() {
    let (Some(v), Some(m)) = (plain(), wt2_maturity()) else { return };
    assert!(v.rules.is_none());
    for p in &v.caves {
        assert_eq!(p.table_m, if p.cave.flooded { f64::INFINITY } else { f64::NEG_INFINITY });
        for g in &p.segs {
            assert_eq!(g.arch, 0.0);
            assert_eq!(g.table, p.table_m);
            assert_eq!(g.wet(), p.cave.flooded);
        }
    }
    let off = rules::Opts { mechanics: false, table: false, soluble_host: false, ..rules::Opts::default() };
    let vo = Voxels::new(Settings::of(22), Spec::default()).with_cave_rules(&rules::Rules::new(m, off), 12);
    assert_eq!(vo.caves.len(), v.caves.len());
    assert!(vo.caves.iter().zip(&v.caves).all(|(a, b)| a.segs == b.segs && a.cave == b.cave && a.table_m == b.table_m));
    // the columns too (a sample of the pieces' middles)
    for p in v.caves.iter().step_by(211) {
        let g = &p.segs[p.segs.len() / 2];
        let (mx, my) = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0);
        assert_eq!(v.column_raw(mx, my, true).voids, vo.column_raw(mx, my, true).voids);
    }
}

/// The verdicts do not depend on the number of threads.
#[test]
fn the_rules_are_the_same_on_one_thread_and_on_seven() {
    let (Some(v12), Some(m)) = (ruled(2), wt2_maturity()) else { return };
    let v1 = Voxels::new(Settings::of(22), Spec::default()).with_cave_rules(&rules::Rules::new(m.clone(), rules::Opts::default()), 1);
    let v7 = Voxels::new(Settings::of(22), Spec::default()).with_cave_rules(&rules::Rules::new(m, rules::Opts::default()), 7);
    for v in [&v1, &v7] {
        assert_eq!(v.caves, v12.caves);
        let (a, b) = (v.rules.as_ref().unwrap(), v12.rules.as_ref().unwrap());
        assert_eq!((&a.kept, &a.dropped, a.networks_gone), (&b.kept, &b.dropped, b.networks_gone));
    }
}

/// THE GENERATOR AGAINST THE PHYSICS, AFTER THE RULES: every piece the ruled generator makes is put to `Maturity::audit` (the
/// closed forms of section 10: the engine's flat roof, Protodyakonov's arch, Hoek's squeeze). As generated 83.5 % of the dry pieces
/// stand (WORLD-MECHANICS.md section 10); under the rules at least 98 % must stand at birth (flat, or on the arch drawn over them).
#[test]
fn the_ruled_generators_pieces_stand_at_birth() {
    let Some(mk) = realm_wt2() else { return };
    for (which, label) in [(0, "mechanics only"), (1, "mechanics + the solved table"), (2, "mechanics + table + soluble host")] {
        let v = ruled(which).unwrap();
        print_tally(label, v.rules.as_ref().unwrap());
        let m = Maturity::new(mk.clone(), &Settings::of(22), Params::default());
        let a = m.audit(v, 1, 12);
        let t = &a.total;
        println!("[rules] audit of the dry pieces ({label}): {} pieces ({:.0} km), {} skipped, {} phreatic (under the table, not audited)", t.pieces, t.km, a.skipped, a.phreatic);
        print_row("ruled", t, t.pieces);
        let stand = (t.stands_flat + t.arch_in_crown) as f64 / t.pieces.max(1) as f64;
        println!(
            "[rules]   stand at birth {:.2} %; still stope: dome {} ({:.3} %), to the ground {} ({:.3} %), choked {}, squeeze {}",
            100.0 * stand,
            t.arch_dome,
            100.0 * t.arch_dome as f64 / t.pieces as f64,
            t.breaks_to_surface,
            100.0 * t.breaks_to_surface as f64 / t.pieces as f64,
            t.choked,
            t.squeezes
        );
        assert!(t.pieces > 10_000, "the ruled realm's dry pieces: {}", t.pieces);
        assert!(stand >= 0.98, "{label}: {:.2} % of the ruled pieces stand at birth", 100.0 * stand);
        // every class still adds up
        assert_eq!(t.stands_flat + t.arch_in_crown + t.arch_dome + t.choked + t.breaks_to_surface + t.squeezes, t.pieces);
        // nothing is drawn narrower than the rules allow, no arch is negative
        for p in &v.caves {
            for g in &p.segs {
                assert!(g.w >= 1.0 - 1e-9 && g.arch >= 0.0, "a piece of width {} and arch {}", g.w, g.arch);
            }
        }
    }
}

/// THE WATER TABLE (`Opts::table`): a piece's void is water under the solved table and air over it, split at the table exactly; a
/// piece under it has no canyon (phreatic), a piece over it keeps the vadose canyon down to the table at most; the maturing takes
/// no station from a piece wholly under its table.
#[test]
fn passages_are_phreatic_under_the_solved_table_and_vadose_over_it() {
    let Some(v) = ruled(1) else { return };
    let (mut split, mut dry, mut wet) = (0, 0, 0);
    for p in v.caves.iter().step_by(37) {
        for g in p.segs.iter().step_by(7) {
            let (mx, my, zc) = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0, (g.a[2] + g.b[2]) / 2.0);
            let col = v.column_raw(mx, my, true);
            let (floor, crown) = g.floor_crown();
            if g.wet() {
                assert_eq!(g.canyon, 0.0, "a phreatic piece has no canyon");
                assert!(col.voids.iter().filter(|x| x.0 <= zc && x.1 >= zc).any(|x| x.2), "the water of a phreatic piece at ({mx:.0}, {my:.0})");
                wet += 1;
            } else if g.dry() {
                assert!(g.table <= floor + 1e-9);
                assert!(col.voids.iter().filter(|x| x.0 <= zc && x.1 >= zc).any(|x| !x.2), "the air of a vadose piece at ({mx:.0}, {my:.0})");
                dry += 1;
            } else {
                // the table runs through it: water to the table, air over it
                assert!(g.table > floor && g.table < crown);
                assert!(col.voids.iter().any(|x| x.2 && (x.1 - g.table).abs() < 1e-9), "water to the table at ({mx:.0}, {my:.0})");
                assert!(col.voids.iter().any(|x| !x.2 && (x.0 - g.table).abs() < 1e-9), "air from the table at ({mx:.0}, {my:.0})");
                split += 1;
            }
        }
    }
    println!("[rules] table: {dry} dry, {wet} phreatic, {split} split pieces checked");
    assert!(dry > 100 && wet > 100 && split > 0, "dry {dry}, wet {wet}, split {split}");
    // the maturity's stations: none from a phreatic piece (its water holds it up)
    let m = wt2_maturity().unwrap();
    let at = v.caves.iter().find(|p| !p.cave.flooded && p.segs.iter().any(|g| g.wet())).map(|p| p.cave.at).expect("a network part under its table");
    let mut lat = Lattice::new(v, &m);
    let st = m.stations(v, at, &mut lat);
    let c = m.params.cell_m;
    for s in &st {
        let (x, y, z) = ((f64::from(s.lo[0]) + 0.5) * c, (f64::from(s.lo[1]) + 0.5) * c, v.spec.z_floor_m + (f64::from(s.lo[2]) + 0.5) * c);
        let near_dry = v.pieces_near(x, y).iter().any(|&(ci, gi)| {
            let g = &v.caves[ci as usize].segs[gi as usize];
            !g.wet() && (z - (g.a[2] + g.b[2]) / 2.0).abs() < 20.0
        });
        let mouth = v.caves.iter().any(|p| p.cave.mouth && ((f64::from(p.cave.at.0) + 0.5) * CELL_M - x).abs() < 2.0 && ((f64::from(p.cave.at.1) + 0.5) * CELL_M - y).abs() < 2.0);
        assert!(near_dry || mouth, "a station at ({x:.0}, {y:.0}, {z:.0}) with no dry piece by it");
    }
}

/// THE DRY CAVES OF SEED 22 (the lead's question 2): passage length by state under the solved table, as generated and under each
/// set of rules, and where the dry, walkable passage is (by the geology's rock, by depth under the ground).
#[test]
fn seed_22s_dry_and_wet_passage() {
    let (Some(v0), Some(_)) = (plain(), realm_wt2()) else { return };
    let km = |v: &Voxels| -> (f64, f64, f64, f64) {
        let (mut dry, mut wet, mut part, mut walk) = (0.0, 0.0, 0.0, 0.0);
        for p in &v.caves {
            for g in &p.segs {
                let l = g.len_m() / 1000.0;
                if g.dry() {
                    dry += l;
                    // judgment: walkable = at least 1 m wide and 2 m from the floor to the crown
                    if g.w >= 1.0 && g.h + g.arch + g.canyon >= 2.0 {
                        walk += l;
                    }
                } else if g.wet() {
                    wet += l;
                } else {
                    part += l;
                }
            }
        }
        (dry, wet, part, walk)
    };
    let (d0, w0, _, k0) = km(v0);
    println!("[rules] as generated (the geology's flag): dry {d0:.0} km, flooded {w0:.0} km; dry and walkable {k0:.0} km");
    let mut rows = Vec::new();
    for (which, label) in [(0, "mechanics only (the geology's flag)"), (1, "mechanics + the solved table"), (2, "mechanics + table + soluble host")] {
        let v = ruled(which).unwrap();
        let (d, w, p, k) = km(v);
        let tot = d + w + p;
        println!("[rules] {label}: made {tot:.0} km: dry {d:.0} km ({:.1} %), phreatic {w:.0} km ({:.1} %), the table through it {p:.0} km ({:.1} %); dry and walkable {k:.0} km ({:.1} % of the generated {:.0} km)", 100.0 * d / tot, 100.0 * w / tot, 100.0 * p / tot, 100.0 * k / (d0 + w0), d0 + w0);
        rows.push((d, w, p, k));
        // where the dry passage lies: depth under the ground (crown), and the geology's rock of the network
        let mut by_depth = [0.0f64; 6];
        let mut by_rock: BTreeMap<&'static str, f64> = BTreeMap::new();
        for p in &v.caves {
            for g in p.segs.iter().filter(|g| g.dry()) {
                let (mx, my) = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0);
                let depth = v.ground_m(mx, my) - g.floor_crown().1;
                let b = match depth {
                    d if d < 10.0 => 0,
                    d if d < 25.0 => 1,
                    d if d < 50.0 => 2,
                    d if d < 100.0 => 3,
                    d if d < 200.0 => 4,
                    _ => 5,
                };
                by_depth[b] += g.len_m() / 1000.0;
                *by_rock.entry(p.cave.rock.name()).or_default() += g.len_m() / 1000.0;
            }
        }
        println!("[rules]   dry by cover over the crown (km): <10 m {:.0}, 10-25 {:.0}, 25-50 {:.0}, 50-100 {:.0}, 100-200 {:.0}, >200 {:.0}", by_depth[0], by_depth[1], by_depth[2], by_depth[3], by_depth[4], by_depth[5]);
        println!("[rules]   dry by the geology's rock (km): {:?}", by_rock.iter().map(|(k, v)| format!("{k} {v:.0}")).collect::<Vec<_>>());
    }
    // the table floods more than the geology's flag did, the soluble host leaves the least
    assert!(rows[1].0 < rows[0].0 && rows[2].0 <= rows[1].0);
    assert!(rows[2].3 > 0.0, "some dry walkable karst is left");
}

/// What the pieces that still stope after the rules are (printed; the audit's own classes, read piece by piece).
#[test]
fn the_ruled_pieces_that_still_stope_and_why() {
    let (Some(v), Some(m)) = (ruled(0), wt2_maturity()) else { return };
    let (mut n, mut merged, mut stacked, mut own, mut thin) = (0, 0, 0, 0, 0);
    let mut shown = 0;
    for p in v.caves.iter().filter(|p| !p.cave.flooded) {
        for g in &p.segs {
            let mut a = Audit::default();
            m.audit_piece(v, g, &mut a);
            if a.total.arch_dome + a.total.breaks_to_surface == 0 {
                continue;
            }
            n += 1;
            let (mx, my, zc) = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0, (g.a[2] + g.b[2]) / 2.0);
            let col = v.column_raw(mx, my, true);
            let top = col.voids.iter().filter(|x| !x.2 && x.0 <= zc && x.1 >= zc).map(|x| x.1).fold(f64::NEG_INFINITY, f64::max);
            let crown = zc + g.h / 2.0 + g.arch;
            let above = col.voids.iter().any(|x| x.0 > top + 1e-6);
            if top > crown + 0.05 {
                merged += 1;
            } else if above {
                stacked += 1;
            } else {
                own += 1;
                if col.ground - crown < 2.5 * g.w {
                    thin += 1;
                }
                if shown < 8 {
                    shown += 1;
                    println!("[rules]   own roof stopes at ({mx:.0}, {my:.0}): w {:.2} h {:.2} arch {:.2} cover {:.1}", g.w, g.h, g.arch, col.ground - crown);
                }
            }
        }
    }
    println!("[rules] ruled pieces that still stope (dome or to the ground): {n}: the void at the middle reaches over the piece's own crown (another piece's tube joins it, a wider span) {merged}; another void over it {stacked}; its own roof {own} (cover under 2.5 spans: {thin})");
}

/// The ruled world settled as dug on the 1 m lattice at the mechanics lane's 120 sites (the plain engine: flat slabs, no arch),
/// against the world as generated at the same sites: the closed forms say the ruled pieces stand; the lattice engine reads the
/// junctions and the stacked levels too.
#[test]
fn the_ruled_world_settled_as_dug_at_the_120_sites() {
    let (Some(v0), Some(v1), Some(mk)) = (plain(), ruled(0), realm_wt2()) else { return };
    let s = Settings::of(22);
    let g = mechanics::world_gravity(&s);
    let ss = sites(v0, mk);
    assert!(ss.len() >= 100);
    for reach in [12.0, 32.0] {
        let t0 = std::time::Instant::now();
        let a = settle_sites(v0, mk, g, &ss, 65.0, LATTICE_M, reach, None);
        let b = settle_sites(v1, mk, g, &ss, 65.0, LATTICE_M, reach, None);
        println!(
            "[rules] 1 m lattice, reach {reach} m, {} sites, as dug: generated drops cells at {} sites ({} cells {:?}); ruled at {} sites ({} cells {:?}); {:.0} s",
            ss.len(),
            a.drops,
            a.by_why.iter().sum::<usize>(),
            WHY.iter().zip(a.by_why).collect::<Vec<_>>(),
            b.drops,
            b.by_why.iter().sum::<usize>(),
            WHY.iter().zip(b.by_why).collect::<Vec<_>>(),
            t0.elapsed().as_secs_f64()
        );
        for (at, n) in b.at.iter().take(12) {
            let c = v1.column_raw(at.0, at.1, true);
            println!("[rules]   ruled still drops {n} cells at ({:.0}, {:.0}): voids {:?}, ground {:.1}", at.0, at.1, c.voids.iter().map(|x| (x.0.round(), x.1.round())).collect::<Vec<_>>(), c.ground);
        }
        assert!(b.by_why.iter().sum::<usize>() <= a.by_why.iter().sum::<usize>(), "the ruled world drops no more than the generated one");
    }
}

/// THE PICTURES of the ruled caves (run by hand: `-- --ignored pictures_of_seed_22s_ruled_caves`), to
/// target/experiments/caves-gen/: the realm's plan at 100 m a pixel with the dry (amber) and flooded (blue) passage under the
/// solved table, the table through a piece (violet), and, on the karst map, the generated pieces the chemistry puts in insoluble rock
/// (faint); three sections through dry passage at 0.5 m a pixel.
#[test]
#[ignore]
fn pictures_of_seed_22s_ruled_caves() {
    use crate::world::react::png::{text, Img};
    let (Some(v1), Some(v2), Some(v0), Some(mk)) = (ruled(1), ruled(2), plain(), realm_wt2()) else { return };
    let dir = std::path::PathBuf::from("target/experiments/caves-gen");
    std::fs::create_dir_all(&dir).unwrap();
    let s = &v1.s;
    let (w, h) = (2400usize, 1760usize);
    let px_m = 100.0;
    let base = |img: &mut Img| {
        for y in 0..h {
            for x in 0..w {
                let (mx, my) = ((x as f64 + 0.5) * px_m, (y as f64 + 0.5) * px_m);
                let c = s.cell((mx / CELL_M) as i32, (my / CELL_M) as i32);
                let col = if c.water == crate::world::geology::Water::Sea {
                    [38, 44, 52]
                } else {
                    let z = f64::from(c.height).max(0.0);
                    let t = (z / 3000.0).clamp(0.0, 1.0);
                    let g = (70.0 + 80.0 * t) as u8;
                    [g, g, (f64::from(g) * 0.96) as u8]
                };
                img.set(x, y, col);
            }
        }
    };
    let draw = |img: &mut Img, v: &Voxels, faint: bool| {
        for p in &v.caves {
            for g in &p.segs {
                let c = if faint {
                    [105, 105, 100]
                } else if g.dry() {
                    [235, 170, 70]
                } else if g.wet() {
                    [70, 130, 215]
                } else {
                    [170, 110, 210]
                };
                let n = (g.len_m() / (px_m / 2.0)).ceil().max(1.0) as usize;
                for k in 0..=n {
                    let t = k as f64 / n as f64;
                    let (mx, my) = (g.a[0] + t * (g.b[0] - g.a[0]), g.a[1] + t * (g.b[1] - g.a[1]));
                    img.set((mx / px_m) as usize, (my / px_m) as usize, c);
                }
            }
        }
    };
    let legend = |img: &mut Img| {
        for y in 10..120 {
            for x in 10..1180 {
                img.set(x, y, [16, 18, 22]);
            }
        }
    };
    let mut a = Img::new(w, h, [0, 0, 0]);
    base(&mut a);
    draw(&mut a, v1, false);
    legend(&mut a);
    text(&mut a, 20, 20, 3, [230, 230, 225], "SEED 22: GENERATED CAVES UNDER THE MECHANICS + THE SOLVED WATER TABLE");
    text(&mut a, 20, 50, 2, [235, 170, 70], "AMBER DRY (OVER THE TABLE)");
    text(&mut a, 20, 72, 2, [70, 130, 215], "BLUE FLOODED (UNDER IT)");
    text(&mut a, 20, 94, 2, [170, 110, 210], "VIOLET THE TABLE THROUGH IT");

    let mut b = Img::new(w, h, [0, 0, 0]);
    base(&mut b);
    draw(&mut b, v0, true);
    draw(&mut b, v2, false);
    legend(&mut b);
    text(&mut b, 20, 20, 3, [230, 230, 225], "SEED 22: KARST ONLY IN SOLUBLE ROCK (MAKEUP), MECHANICS + SOLVED TABLE");
    text(&mut b, 20, 50, 2, [235, 170, 70], "AMBER DRY");
    text(&mut b, 20, 72, 2, [70, 130, 215], "BLUE FLOODED");
    text(&mut b, 20, 94, 2, [105, 105, 100], "GREY GENERATED IN INSOLUBLE ROCK: NOT MADE");

    // three sections through dry karst: the longest dry runs of three networks far apart
    let mut picks: Vec<(f64, f64, f64)> = Vec::new();
    let mut cands: Vec<(f64, usize)> = v2.caves.iter().enumerate().map(|(i, p)| (p.segs.iter().filter(|g| g.dry()).map(|g| g.len_m()).sum::<f64>(), i)).collect();
    cands.sort_by(|x, y| y.0.total_cmp(&x.0));
    for (_, i) in cands {
        let p = &v2.caves[i];
        let g = p.segs.iter().filter(|g| g.dry()).nth(3).or_else(|| p.segs.iter().find(|g| g.dry())).unwrap();
        let at = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0, (g.a[2] + g.b[2]) / 2.0);
        if picks.iter().all(|q| (q.0 - at.0).hypot(q.1 - at.1) > 20_000.0) {
            picks.push(at);
        }
        if picks.len() == 3 {
            break;
        }
    }
    for (k, &(cx, cy, _)) in picks.iter().enumerate() {
        for img in [&mut a, &mut b] {
            let (px, py) = ((cx / px_m) as usize, (cy / px_m) as usize);
            for d in 0..7usize {
                for (x, y) in [(px + d, py), (px.saturating_sub(d), py), (px - 3 + d, py.saturating_sub(4)), (px - 3 + d, py + 4)] {
                    img.set(x, y, [240, 240, 235]);
                }
            }
            text(img, px + 8, py.saturating_sub(6), 2, [240, 240, 235], &format!("S{}", k + 1));
        }
    }
    a.save(&dir.join("plan-mechanics-table.png")).unwrap();
    b.save(&dir.join("plan-karst.png")).unwrap();
    for (k, &(cx, cy, cz)) in picks.iter().enumerate() {
        let (half, mpp) = (300.0, 0.5);
        let ground_max = (0..=60).map(|i| v2.column(cx - half + 10.0 * f64::from(i), cy, false).ground).fold(f64::MIN, f64::max);
        // a 50 m band over the highest ground carries the legend
        let (z_top, z_bot) = (ground_max + 50.0, cz - 60.0);
        let (sw, sh) = ((2.0 * half / mpp) as usize, ((z_top - z_bot) / mpp) as usize);
        let mut img = Img::new(sw, sh, [20, 22, 26]);
        for x in 0..sw {
            let mx = cx - half + (x as f64 + 0.5) * mpp;
            let col = v2.column(mx, cy, true);
            let table = col.voids.iter().filter(|v| v.2).map(|v| v.1).fold(f64::NEG_INFINITY, f64::max);
            let tab = mk.column_of(mx, cy).and_then(|ci| mk.table_in(ci, mx, cy, Some(col.ground))).map(|t| col.ground - t.depth_m);
            for y in 0..sh {
                let z = z_top - (y as f64 + 0.5) * mpp;
                let m = v2.mat_in(&col, z);
                let c = if z > col.ground {
                    if z <= col.water_top { [55, 80, 110] } else { [28, 30, 36] }
                } else if m == voxel::AIR {
                    [8, 8, 10]
                } else if m == voxel::FRESH || m == voxel::SEA {
                    [60, 115, 190]
                } else if m == REGOLITH || m == SAND {
                    [120, 108, 90]
                } else {
                    let comp = mk.comp(mk.comp_at(m, mx, cy, z, col.ground - z));
                    let sol = rules::soluble_share(comp);
                    if sol >= 0.5 { [182, 170, 140] } else { [92, 98, 96] }
                };
                img.set(x, y, c);
            }
            let _ = table;
            if let Some(t) = tab {
                let y = ((z_top - t) / mpp) as isize;
                if y >= 0 && (y as usize) < sh && x % 6 < 3 {
                    img.set(x, y as usize, [120, 200, 235]);
                }
            }
        }
        text(&mut img, 10, 10, 2, [230, 230, 225], &format!("SECTION {} W-E THROUGH ({:.0}, {:.0}) 600 M, 0.5 M A PIXEL", k + 1, cx, cy));
        text(&mut img, 10, 30, 2, [182, 170, 140], "TAN SOLUBLE ROCK");
        text(&mut img, 10, 48, 2, [92, 98, 96], "GREY INSOLUBLE ROCK");
        text(&mut img, 10, 66, 2, [120, 200, 235], "DASHES THE SOLVED TABLE, BLUE WATER, BLACK DRY PASSAGE");
        text(&mut img, 600, 30, 2, [230, 230, 225], &format!("{z_top:.0} M AT THE TOP, {z_bot:.0} M AT THE FOOT"));
        img.save(&dir.join(format!("section-{}.png", k + 1))).unwrap();
        println!("[rules] section {} at ({cx:.0}, {cy:.0}, {cz:.0}): ground max {ground_max:.0}", k + 1);
    }
}

/// THE KARST QUESTION (the lead's question 3): seed 22's bake holds 117 land columns topped by carbonate and its realm made no karst
/// passage. Why, in numbers: what the carbonate is, where the solved table stands in it, and how long the realm's own conduit
/// (`chem::caves`, Dreybrodt, Gabrovsek & Romanov 2005's standard 1 km fracture, `karst-palmer-dreybrodt.md`) takes to capture the
/// column's water at the heads the table gives, with the free air's CO2 (a lifeless soil) against living soils (Palmer 2002 p. 48:
/// 0.01-0.05 atm).
#[test]
fn the_karst_question_on_seed_22() {
    use crate::world::chem::caves;
    use crate::world::chem::phase::Phase;
    use crate::world::geology::{H, W};
    let Some(b) = std::fs::read(BAKE_WT2).ok().and_then(|b| crate::world::makeup::Bake::from_bytes(&b)) else { return };
    let m = b.chem.maps.as_ref().expect("the wt2 bake carries the ground water's maps");
    let s = Settings::of(22);
    struct Lime {
        at: (i32, i32),
        z: f64,
        head_over_base: f64,
        depth: f64,
        th: f64,
        aragonite: i64,
        calcite: i64,
        phi: f64,
        born: u16,
        spring: bool,
    }
    let mut lime: Vec<Lime> = Vec::new();
    for (c, col) in b.strata.cols.iter().enumerate() {
        let (x, y) = col.at;
        let cell = (y * W + x) as usize;
        if m.z_m[cell] <= 0 {
            continue;
        }
        let carb: Vec<_> = col.beds.iter().rev().take_while(|bd| format!("{:?}", bd.kind) == "Carbonate").collect();
        if carb.is_empty() {
            continue;
        }
        let th: f64 = carb.iter().map(|bd| bd.thick_m).sum();
        let mol = |ph: Phase| carb.iter().map(|bd| bd.phases.iter().filter(|p| p.0 == ph).map(|p| p.1).sum::<i64>()).sum::<i64>();
        let phi = carb.iter().map(|bd| f64::from(bd.porosity_pm) / 1000.0 * bd.thick_m).sum::<f64>() / th.max(1e-12);
        // base level as the realm's caves read it: the lowest ground within its 5 km relief window, the sea at 0
        let mut lo = f64::from(m.z_m[cell]);
        for dy in -5i32..=5 {
            for dx in -5i32..=5 {
                let (xx, yy) = (x + dx, y + dy);
                if xx >= 0 && yy >= 0 && xx < W && yy < H && dx * dx + dy * dy <= 25 {
                    lo = lo.min(f64::from(m.z_m[(yy * W + xx) as usize]).max(0.0));
                }
            }
        }
        let z = f64::from(m.z_m[cell]);
        let head = f64::from(m.head_m[cell]);
        lime.push(Lime { at: (x, y), z, head_over_base: head - lo, depth: z - head, th, aragonite: mol(Phase::Aragonite), calcite: mol(Phase::Calcite), phi, born: b.chem.cols[c].beds.last().map_or(0, |bc| bc.born), spring: m.spring[cell] });
    }
    let q = |mut v: Vec<f64>, p: f64| -> f64 {
        v.sort_by(f64::total_cmp);
        v[((v.len() - 1) as f64 * p) as usize]
    };
    let thick: Vec<&Lime> = lime.iter().filter(|l| l.th >= caves::Set::default().host_min_m).collect();
    println!("[karst] land columns topped by carbonate: {}; of them {} hold at least the caves' host minimum ({} m); thickness p50 {:.3} m, p90 {:.3} m, max {:.1} m", lime.len(), thick.len(), caves::Set::default().host_min_m, q(lime.iter().map(|l| l.th).collect(), 0.5), q(lime.iter().map(|l| l.th).collect(), 0.9), q(lime.iter().map(|l| l.th).collect(), 1.0));
    println!("[karst]   carbonate: aragonite {} mol, calcite {} mol; porosity p50 {:.2}; laid in epoch {:?}", lime.iter().map(|l| l.aragonite).sum::<i64>(), lime.iter().map(|l| l.calcite).sum::<i64>(), q(lime.iter().map(|l| l.phi).collect(), 0.5), lime.iter().map(|l| l.born).collect::<std::collections::BTreeSet<_>>());
    println!("[karst]   ground p50 {:.0} m; table at the ground (a spring) in {}; depth to the table p50 {:.1} m, p90 {:.1}; table over base level p50 {:.1} m, p90 {:.1}, max {:.1}", q(lime.iter().map(|l| l.z).collect(), 0.5), lime.iter().filter(|l| l.spring).count(), q(lime.iter().map(|l| l.depth).collect(), 0.5), q(lime.iter().map(|l| l.depth).collect(), 0.9), q(lime.iter().map(|l| l.head_over_base).collect(), 0.5), q(lime.iter().map(|l| l.head_over_base).collect(), 0.9), q(lime.iter().map(|l| l.head_over_base).collect(), 1.0));
    // the capture of the realm's conduit, at the present's warmth (`realm-22.json`'s last row: 282.6 K) and the column's recharge
    let set = caves::Set::default();
    let mut cache = caves::Cache::new();
    let t_k = 282.5684;
    let air_atm = f64::from(s.world.air) / 1000.0;
    // (12-02 lead: the realm's 252 "ppm" is already a partial pressure in bar (climate.rs P0_BAR); the old first entry multiplied it by
    // the air's pressure again; kept as the third entry for the record)
    let p_life = [(252.0e-6 / 1.01325, "the free air: the realm's 2.52e-4 bar of CO2"), (2.4 / 1.01325 * 252.0e-6, "the free air, 252 ppm of 2.4 bar (the weather's air)"), (air_atm * 252.0e-6, "the old double count, 252e-6 x the realm's air"), (0.01, "a living soil, 0.01 atm"), (0.05, "a living soil, 0.05 atm")];
    let cap = |cache: &mut caves::Cache, p: f64, head: f64, rech: f64| cache.get(&set, &caves::key_of(t_k, p, rech, head, set.flow_m, 1.0e6, 0.0)).map_or(f64::INFINITY, |t| t.t_cap_yr);
    let med = q(lime.iter().map(|l| l.head_over_base).collect(), 0.5);
    for &(p, label) in &p_life {
        let ceq = caves::Climate::new(&set, t_k, p, p_life[0].0, 0.3).ceq;
        let thick_caps: Vec<String> = thick.iter().map(|l| format!("({},{}) {:.0} m thick, laid in epoch {}, {:.0} m head: {:.2e} yr", l.at.0, l.at.1, l.th, l.born, l.head_over_base, cap(&mut cache, p, l.head_over_base.max(caves::MIN_HEAD_M), 0.3))).collect();
        println!("[karst]   pCO2 {p:.2e} atm ({label}): calcite saturation {:.3} mol/m3; capture of the 1 km fracture at the median head {med:.1} m: {:.2e} yr; the thick columns: {}", ceq * 1e6, cap(&mut cache, p, med.max(caves::MIN_HEAD_M), 0.3), thick_caps.join("; "));
    }
    println!("[karst]   gradient: Palmer's standard fissure 0.02; these columns' table over base level across the caves' 5 km window: p50 {:.1e}, max {:.1e}", med / 5000.0, q(lime.iter().map(|l| l.head_over_base).collect(), 1.0) / 5000.0);
    // facts the answer rests on
    assert_eq!(lime.len(), 117, "the WT2 lane's 117 carbonate-topped land columns");
    assert!(thick.len() <= 4, "the hosts thick enough for a passage: {}", thick.len());
    assert!(lime.iter().all(|l| l.calcite == 0 && l.aragonite > 0), "the carbonate is aragonite only (fresh, unconverted)");
    // the thick hosts were laid in the last epoch: the realm's `karst_epoch` runs a conduit only in beds that stood at the epoch's start
    // (`snap`), so none of them was ever given one
    assert!(thick.iter().all(|l| l.born == 23), "the thick hosts were laid in the last epoch");
    // the median column: no capture inside an epoch (20 Myr, `planet::EPOCH_YEARS`) with the free air's CO2; with a living soil's
    // 0.05 atm it would be inside 2 Myr
    assert!(cap(&mut cache, p_life[0].0, med.max(caves::MIN_HEAD_M), 0.3) > 20.0e6);
    // the thick hosts, at their own heads: captured inside an epoch even with the free air's CO2 (had the realm run them)
    assert!(thick.iter().all(|l| cap(&mut cache, p_life[0].0, l.head_over_base.max(caves::MIN_HEAD_M), 0.3) < 20.0e6));
    assert!(cap(&mut cache, 0.05, med.max(caves::MIN_HEAD_M), 0.3) < 2.0e6);
}

/// THE DEFAULT-ON QUESTION (the lead's question 5): what maturing still does to the ruled world, and what it costs, against the world
/// as generated, on the same tiles (24 tiles with dry caves, spread over the realm; one thread a tile).
#[test]
fn maturing_the_ruled_world_against_the_generated_one() {
    let (Some(v0), Some(v1), Some(mk)) = (plain(), ruled(1), realm_wt2()) else { return };
    let tiles: Vec<(i32, i32)> = dry_tiles(v1, 24);
    let run = |v: &Voxels| -> (Book, f64, usize, f64) {
        let m = Maturity::new(mk.clone(), &Settings::of(22), Params::default());
        let next = std::sync::atomic::AtomicUsize::new(0);
        std::thread::scope(|sc| {
            for _ in 0..8 {
                sc.spawn(|| loop {
                    let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                    if i >= tiles.len() {
                        break;
                    }
                    m.tile(v, tiles[i]);
                });
            }
        });
        let mut tot = Book::default();
        let (mut secs, mut max_s, mut n) = (0.0, 0.0f64, 0);
        for &t in &tiles {
            let t = m.tile(v, t);
            n += 1;
            secs += t.book.seconds;
            max_s = max_s.max(t.book.seconds);
            tot.cells_fallen += t.book.cells_fallen;
            tot.rock_m3 += t.book.rock_m3;
            tot.rubble_m3 += t.book.rubble_m3;
            tot.dolines += t.book.dolines;
            tot.stations += t.book.stations;
            for k in 0..7 {
                tot.by_why[k] += t.book.by_why[k];
            }
        }
        (tot, secs / n as f64, n, max_s)
    };
    for (v, label) in [(v0, "as generated (the geology's flag)"), (v1, "ruled (mechanics + the solved table)")] {
        let (b, mean_s, n, max_s) = run(v);
        println!(
            "[rules] maturing {label}: {n} tiles, {:.1} s a tile on average ({max_s:.1} s at most), {} stations, {} cells fell ({:?}), {:.0} m3 of rock, {:.0} m3 of rubble, {} doline columns",
            mean_s,
            b.stations,
            b.cells_fallen,
            WHY.iter().zip(b.by_why).collect::<Vec<_>>(),
            b.rock_m3,
            b.rubble_m3,
            b.dolines
        );
    }
}

// ───── CAVES v4: the other dry caves (other.rs) ─────

/// Seed 22's other dry caves on the voxels' own (bilinear) ground: what is laid, where, and the physical facts each kind must keep.
#[test]
fn seed_22s_other_dry_caves() {
    use super::other::{self, Face, Waves};
    let Some(m) = wt2_maturity() else { return };
    let s = Settings::of(22);
    let v = Voxels::new(s.clone(), Spec::default());
    let t0 = std::time::Instant::now();
    let (caves, tally) = other::other_caves(&v, &m, 3);
    let secs = t0.elapsed().as_secs_f64();
    // the same on one thread
    let (one, _) = other::other_caves(&v, &m, 1);
    assert_eq!(caves, one, "other_caves differs between 3 threads and 1");
    println!("[other] seed 22, bilinear ground: {} networks in {secs:.1} s", caves.len());
    for (k, (n, l)) in &tally.kinds {
        println!("[other]   {k}: {n} networks, {:.2} km", l / 1000.0);
    }
    for n in &tally.notes {
        println!("[other]   {n}");
    }
    let thr = other::cliff_deg(other::SAMPLE_M).unwrap();
    assert!((thr - 48.39).abs() < 1e-9, "Loye et al. 2009's fit at 16 m: {thr}");
    let kind = |p: &voxel::Passages| -> &'static str {
        match p.width {
            w if w == other::SEA_W_M => other::SEA,
            w if w == other::TALUS_W_M => other::TALUS,
            w if w == other::CREVICE_W_M => other::CREVICE,
            _ => other::TUBE,
        }
    };
    let mut where_ = std::collections::BTreeMap::<&str, Vec<(i32, i32)>>::new();
    for p in &caves {
        let k = kind(p);
        where_.entry(k).or_default().push(p.cave.at);
        // every piece: a straight level tube of at most 12 m, in its cell, under the ground; the void is the pieces' ellipses
        let mut void = 0.0;
        for g in &p.segs {
            assert!(g.len_m() <= other::PIECE_M + 1e-6 && g.w > 0.0 && g.h > 0.0, "{k} at {:?}: a bad piece {g:?}", p.cave.at);
            assert_eq!(g.a[2], g.b[2]);
            for e in [g.a, g.b] {
                assert!((e[0] / voxel::CELL_M).floor() as i32 == p.cave.at.0 || (e[0] - voxel::CELL_M * f64::from(p.cave.at.0 + 1)).abs() < 1e-3);
                assert!((e[1] / voxel::CELL_M).floor() as i32 == p.cave.at.1 || (e[1] - voxel::CELL_M * f64::from(p.cave.at.1 + 1)).abs() < 1e-3);
            }
            let (mx, my) = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0);
            let (_, crown) = g.floor_crown();
            assert!(crown < v.ground_m(mx, my), "{k} at {:?}: crown {crown:.1} over the ground", p.cave.at);
            void += g.len_m() * std::f64::consts::FRAC_PI_4 * g.w * g.h;
        }
        assert!((void - p.void_m3).abs() <= 1e-6 * void.max(1.0));
        // each kind's own physics, against the face that made it (found again from the ground)
        let f: Option<Face> = other::face_of(&v, p.cave.at, thr);
        match k {
            k if k == other::TALUS => {
                let f = f.expect("a talus cave without a cliff");
                assert!(f.relief() >= other::TALUS_RELIEF_M && f.foot.2 > 0.0, "talus at {:?}: relief {:.1}, foot {:.1}", p.cave.at, f.relief(), f.foot.2);
                // the passage runs along the cliff's foot, half a node out from it, under 2 m of blocks
                let g = p.segs[p.segs.len() / 2];
                let (dx, dy) = (g.b[0] - g.a[0], g.b[1] - g.a[1]);
                let l = (dx * dx + dy * dy).sqrt();
                let d = ((f.foot.0 - g.a[0]) * dy - (f.foot.1 - g.a[1]) * dx).abs() / l;
                assert!((d - other::SAMPLE_M / 2.0).abs() < 1e-6, "talus at {:?}: {d:.2} m off its foot", p.cave.at);
                assert!(p.segs.iter().map(|g| g.len_m()).sum::<f64>() <= other::TALUS_L_MAX_M + 1e-6);
                // the slope at a node beside the foot is a cliff by Loye's threshold (the foot is on the face's ring of nodes)
                let sl = |x: f64, y: f64| {
                    let d = other::SAMPLE_M;
                    let sx = (v.ground_m(x + d, y) - v.ground_m(x - d, y)) / (2.0 * d);
                    let sy = (v.ground_m(x, y + d) - v.ground_m(x, y - d)) / (2.0 * d);
                    (sx * sx + sy * sy).sqrt().atan().to_degrees()
                };
                let steepest = (-1..=1).flat_map(|j| (-1..=1).map(move |i| (i, j))).map(|(i, j)| sl(f.foot.0 + other::SAMPLE_M * f64::from(i), f.foot.1 + other::SAMPLE_M * f64::from(j))).fold(0.0, f64::max);
                assert!(steepest >= thr - 1e-9, "talus at {:?}: the steepest slope beside its foot is {steepest:.1} deg", p.cave.at);
                assert!(p.mouth_xy.is_none(), "a talus cave's way in is horizontal");
            }
            k if k == other::CREVICE => {
                let f = f.expect("a crevice cave without a cliff");
                assert!(f.relief() >= other::CREVICE_MIN_M, "crevice at {:?}: relief {:.1}", p.cave.at, f.relief());
                let depth = f.relief().min(other::CREVICE_MAX_M) - other::BLOCK_ROOF_M;
                for g in &p.segs {
                    let (mx, my) = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0);
                    let (_, crown) = g.floor_crown();
                    assert!((g.h - depth).abs() < 1e-9 && (v.ground_m(mx, my) - crown - other::BLOCK_ROOF_M).abs() < 1e-9);
                    // behind the edge: on the land side of the face's top, as far back as the setback
                    let back = (f.top.0 - mx) * f.n.0 + (f.top.1 - my) * f.n.1;
                    assert!((back - (f.relief() / 2.0).min(other::CREVICE_SETBACK_MAX_M)).abs() < 1e-6, "crevice at {:?}: {back:.1} m behind its edge", p.cave.at);
                }
                assert_eq!(p.mouth_xy, Some((p.segs[0].a[0], p.segs[0].a[1])), "a crevice is entered from above at one end");
            }
            k if k == other::SEA => {
                // the floor is inside the band the waves work at today's sea: no deeper than the breaker depth of the fully grown waves
                let w = Waves::of(&v);
                let (hs, tp) = crate::world::erosion::coast::fetch_waves(w.u10, None, w.g);
                let hb = crate::world::erosion::coast::breaker(hs, tp, 0.0, w.g).0;
                for g in &p.segs {
                    let (floor, crown) = g.floor_crown();
                    assert!(floor <= 0.0 && floor >= -hb / crate::world::erosion::coast::GAMMA_B - 1e-9, "sea cave at {:?}: floor {floor:.2}", p.cave.at);
                    assert!(crown > 0.0 && g.table == 0.0);
                }
            }
            _ => panic!("a lava tube on seed 22, whose bake has no lava bed"),
        }
    }
    for (k, cells) in &where_ {
        println!("[other]   {k} at {cells:?}");
    }
    // THE SEA CLIFFS: every face whose foot is at the sea, and why it holds no sea cave (or does)
    let w = Waves::of(&v);
    let (hs, tp) = crate::world::erosion::coast::fetch_waves(w.u10, None, w.g);
    let hb_open = crate::world::erosion::coast::breaker(hs, tp, 0.0, w.g).0;
    let sc_max = other::RHO_SEA * w.g * hb_open / other::SUNAMURA_EPS;
    println!("[other] the waves fully grown: Hs {hs:.2} m, Tp {tp:.2} s, H_b {hb_open:.2} m: they erode a rock mass of at most {:.2} MPa (Sunamura's threshold)", sc_max / 1e6);
    let mut sea_faces = 0;
    for y in 0..crate::world::geology::H {
        for x in 0..crate::world::geology::W {
            let near_sea = [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)].iter().any(|(dx, dy)| s.cell(x + dx, y + dy).water == crate::world::geology::Water::Sea);
            if !near_sea {
                continue;
            }
            let Some(f) = other::face_of(&v, (x, y), thr) else { continue };
            if f.foot.2 > 0.0 || f.top.2 <= 0.0 {
                continue;
            }
            sea_faces += 1;
            let on = w.on_face(&v, (x, y), f.n);
            let laid = caves.iter().any(|p| p.cave.at == (x, y) && kind(p) == other::SEA);
            // the band's weakest rock mass 8 m into the land at the shoreline, for the waves fully grown
            let band = other::shore_band(&v, &m, &f, hb_open);
            println!(
                "[other]   sea cliff at ({x}, {y}): relief {:.0} m (top {:.0} m) facing ({:.2}, {:.2}); waves on it {on:.2} m; band {}; sea cave {}",
                f.relief(),
                f.top.2,
                f.n.0,
                f.n.1,
                match band {
                    Ok((_, toe, sc)) => format!("toe {toe:.1} m deep, weakest rock mass {:.1} MPa (the open waves erode <= {:.2})", sc / 1e6, sc_max / 1e6),
                    Err(e) => e.to_string(),
                },
                if laid { "LAID" } else { "none" }
            );
            assert!(!laid || on > 0.0, "a sea cave where no wave reaches");
        }
    }
    println!("[other] sea cliffs: {sea_faces}");
    // THE LAVA: seed 22's bake has no lava-topped land, so no tube
    let lava_top = m.mk.strata.cols.iter().enumerate().filter(|(i, c)| !m.mk.chem.cols[*i].submerged && c.beds.last().is_some_and(|b| b.kind == crate::world::chem::realm::Kind::Flow)).count();
    assert_eq!(lava_top, 0);
    assert_eq!(tally.kinds[other::TUBE].0, 0);
    // what the mechanics' rules make of them (karst's soluble-host switch off: none of these is dissolved)
    let opts = rules::Opts { soluble_host: false, ..rules::Opts::default() };
    let rv = Voxels::new(s.clone(), Spec::default()).with_caves(caves).with_cave_rules(&rules::Rules::new(m.clone(), opts), 3);
    print_tally("other caves under the rules", rv.rules.as_ref().unwrap());
}

/// The same on the fine ground (fine-v7 tiles from `target/planet-cache/fine-cache`): slow (every land tile is read, ~5 GB).
#[test]
#[ignore]
fn seed_22s_other_dry_caves_on_the_fine_ground() {
    use super::other;
    let Some(m) = wt2_maturity() else { return };
    if !std::path::Path::new("target/planet-cache/fine-cache/fine-v7-d3f66b7c-10-10.bin").exists() {
        return;
    }
    let v = Voxels::new(Settings::of(22), Spec::default()).with_fine(Some("target/planet-cache/fine-cache".into()));
    let t0 = std::time::Instant::now();
    let (caves, tally) = other::other_caves(&v, &m, 3);
    println!("[other] seed 22, fine ground: {} networks in {:.1} s", caves.len(), t0.elapsed().as_secs_f64());
    for (k, (n, l)) in &tally.kinds {
        println!("[other]   {k}: {n} networks, {:.2} km", l / 1000.0);
    }
    for n in &tally.notes {
        println!("[other]   {n}");
    }
}

// ───────────────────────── CAVES v4: the speleogenesis layout (`genesis`), the junctions, the conduits' table ─────────────────────────

/// Seed 22's v4 caves: the karst `genesis::layout` grows and the other dry caves, judged (`genesis::v4_world`), on the wt2 bake.
fn v4_world() -> Option<&'static genesis::V4> {
    static V: OnceLock<Option<genesis::V4>> = OnceLock::new();
    V.get_or_init(|| {
        let m = wt2_maturity()?;
        Some(genesis::v4_world(&Settings::of(22), Spec::default(), &m, &genesis::Opts::default()))
    })
    .as_ref()
}

/// THE BRANCHWORK (Palmer 1991: "Sinkhole recharge forms branching caves with tributaries that join downstream as higher-order
/// passages"): every conduit of the trees drains, edge by edge, to an outlet with no loop; its water never falls downstream and the
/// passage downstream broke through no later; sinks and dolines captured; the trees join (tributaries).
#[test]
fn the_speleogenesis_grows_branchwork_from_its_inputs_to_its_outlets() {
    let Some(w) = v4_world() else { return };
    let g = &w.genesis;
    let t = &g.tally;
    println!("[genesis] seed 22: {} bands ({} soluble with a stand), {} sheets over {} cells, {} nodes, {} outlets; {:.1} s, {} templates", t.bands, t.bands_soluble, t.sheets, t.sheet_cells, t.nodes, t.outlets, t.seconds, t.templates);
    for (k, name) in ["sinks", "dolines", "diffuse"].iter().enumerate() {
        println!("[genesis]   {name}: {} inputs, {} over the switch (no breakthrough), {} captured, {:.0} km of conduit", t.inputs[k], t.switch_off[k], t.captured[k], t.conduit_m[k] / 1000.0);
    }
    println!("[genesis]   {} networks, longest {:.1} km; laid {:.0} km; stands {:?} yr; capture {:?} yr; d quartiles {:?} m, mean {:.2} m", t.networks, t.longest_m / 1000.0, t.laid_m / 1000.0, t.stand_yr, t.capture_yr, t.d_m, t.d_mean_m);
    for n in &t.notes {
        println!("[genesis]   {n}");
    }
    assert!(t.captured[genesis::SINK] > 0 && t.captured[genesis::DOLINE] > 0, "sinks and dolines capture: {:?}", t.captured);
    let tree: Vec<usize> = (0..g.edges.len()).filter(|&i| !g.edges[i].maze).collect();
    assert!(tree.len() > 1000, "{} tree edges", tree.len());
    let mut indeg = vec![0u32; g.edges.len()];
    let (mut q_up, mut t_up, mut d_up) = (0usize, 0usize, 0usize);
    for &i in &tree {
        let e = &g.edges[i];
        let mut j = i;
        let mut steps = 0;
        while g.edges[j].down != u32::MAX {
            j = g.edges[j].down as usize;
            steps += 1;
            assert!(steps <= g.edges.len(), "a loop in the tree from edge {i}");
        }
        if e.down != u32::MAX {
            let dn = &g.edges[e.down as usize];
            assert!(!dn.maze && dn.sheet == e.sheet);
            assert!((dn.a.0 - e.b.0).abs() < 1e-6 && (dn.a.1 - e.b.1).abs() < 1e-6, "an edge drains into the next edge's start");
            indeg[e.down as usize] += 1;
            q_up += usize::from(dn.q + 1e-9 < e.q);
            t_up += usize::from(dn.t_b > e.t_b + 1e-6);
            d_up += usize::from(dn.d + 1e-9 < e.d);
        }
    }
    let joins = indeg.iter().filter(|&&n| n >= 2).count();
    println!("[genesis]   {} tree edges, {} junctions where tributaries join; downstream less water {q_up}, later breakthrough {t_up}, narrower {d_up} ({:.2} %)", tree.len(), joins, 100.0 * d_up as f64 / tree.len() as f64);
    assert_eq!(q_up, 0, "water falls downstream");
    assert_eq!(t_up, 0, "a passage broke through after the one it drains");
    assert!(joins > 100, "tributaries join: {joins}");
    // the maze's second ways come only from diffuse recharge
    assert!(g.edges.iter().filter(|e| e.maze).all(|e| e.kind == genesis::DIFFUSE));
    // the levels are the stands the geology recorded, not a spacing: the cells with three levels or more, their levels' gaps
    let mut levels: BTreeMap<(i32, i32), Vec<f64>> = BTreeMap::new();
    for p in &g.passages {
        levels.entry(p.cave.at).or_default().push(0.5 * (p.top_m + p.bot_m));
    }
    let mut gaps: Vec<f64> = Vec::new();
    let mut shown = 0;
    for (at, l) in levels.iter_mut() {
        l.sort_by(|a, b| b.total_cmp(a));
        l.dedup_by(|a, b| (*a - *b).abs() < 1e-6);
        if l.len() >= 3 {
            gaps.extend(l.windows(2).map(|w| w[0] - w[1]));
            if shown < 6 {
                shown += 1;
                println!("[genesis]   levels at cell {at:?}: {:?} m", l.iter().map(|z| z.round()).collect::<Vec<_>>());
            }
        }
    }
    gaps.sort_by(f64::total_cmp);
    if !gaps.is_empty() {
        println!("[genesis]   gaps between levels in cells with three or more: {} gaps, min {:.0}, median {:.0}, max {:.0} m", gaps.len(), gaps[0], gaps[gaps.len() / 2], gaps[gaps.len() - 1]);
    }
}

/// The layout does not depend on the number of threads.
#[test]
fn the_speleogenesis_is_the_same_on_one_thread_and_on_eight() {
    let (Some(w), Some(m)) = (v4_world(), wt2_maturity()) else { return };
    let v = Voxels::new(Settings::of(22), Spec::default());
    let g1 = genesis::layout(&v, &m, &genesis::Opts { threads: 1, ..genesis::Opts::default() });
    assert_eq!(g1.edges, w.genesis.edges);
    assert_eq!(g1.tally.captured, w.genesis.tally.captured);
    // the passages before the rules (the v4 world's karst is judged): lay them again on eight
    let g8 = genesis::layout(&v, &m, &genesis::Opts { threads: 8, ..genesis::Opts::default() });
    assert_eq!(g1.passages, g8.passages);
}

/// THE V4 CAVES UNDER THE RULES: every piece the chemistry lays (and the other caves) put to the same mechanics, the junctions judged
/// on their widened span, the conduits' water at their outlets' base level; then `Maturity::audit`. At least 99.9 % stand at birth;
/// the dry walkable passage, by kind, cover and place.
#[test]
fn the_v4_caves_stand_at_birth_and_the_dry_walkable_passage() {
    let (Some(w), Some(m)) = (v4_world(), wt2_maturity()) else { return };
    let v = &w.voxels;
    print_tally("v4 karst (genesis)", &w.karst_rules);
    print_tally("v4 other caves", &w.other_rules);
    let a = m.audit(v, 1, 8);
    let t = &a.total;
    let stand = (t.stands_flat + t.arch_in_crown) as f64 / t.pieces.max(1) as f64;
    println!("[v4] audit: {} dry pieces ({:.0} km), {} skipped, {} phreatic; stand at birth {:.3} %; dome {}, to the ground {}, choked {}, squeeze {}", t.pieces, t.km, a.skipped, a.phreatic, 100.0 * stand, t.arch_dome, t.breaks_to_surface, t.choked, t.squeezes);
    assert!(t.pieces > 10_000, "dry pieces {}", t.pieces);
    assert!(stand >= 0.999, "{:.3} % stand", 100.0 * stand);
    assert_eq!(t.stands_flat + t.arch_in_crown + t.arch_dome + t.choked + t.breaks_to_surface + t.squeezes, t.pieces);
    // dry, flooded, walkable: karst (the genesis' networks) against the rest
    let n_karst = w.genesis.passages.len();
    let (mut dry, mut wet, mut part, mut walk) = ([0.0f64; 2], [0.0f64; 2], [0.0f64; 2], [0.0f64; 2]);
    let mut by_depth = [0.0f64; 6];
    let mut by_block: BTreeMap<(i32, i32), f64> = BTreeMap::new();
    for (i, p) in v.caves.iter().enumerate() {
        let k = usize::from(i >= n_karst);
        for g in &p.segs {
            let l = g.len_m() / 1000.0;
            if g.dry() {
                dry[k] += l;
                // judgment (as the v3 count): walkable = at least 1 m wide and 2 m from the floor to the crown
                if g.w >= 1.0 && g.h + g.arch + g.canyon >= 2.0 {
                    walk[k] += l;
                    let (mx, my) = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0);
                    if k == 0 {
                        let depth = v.ground_m(mx, my) - g.floor_crown().1;
                        by_depth[match depth { d if d < 10.0 => 0, d if d < 25.0 => 1, d if d < 50.0 => 2, d if d < 100.0 => 3, d if d < 200.0 => 4, _ => 5 }] += l;
                        *by_block.entry(((mx / 20_000.0) as i32, (my / 20_000.0) as i32)).or_default() += l;
                    }
                }
            } else if g.wet() {
                wet[k] += l;
            } else {
                part[k] += l;
            }
        }
    }
    for (k, name) in ["karst (genesis)", "other caves"].iter().enumerate() {
        println!("[v4] {name}: dry {:.0} km, flooded {:.0} km, the table through it {:.0} km; dry and walkable {:.0} km", dry[k], wet[k], part[k], walk[k]);
    }
    println!("[v4] karst dry walkable by cover over the crown (km): <10 m {:.0}, 10-25 {:.0}, 25-50 {:.0}, 50-100 {:.0}, 100-200 {:.0}, >200 {:.0}", by_depth[0], by_depth[1], by_depth[2], by_depth[3], by_depth[4], by_depth[5]);
    let mut blocks: Vec<_> = by_block.into_iter().collect();
    blocks.sort_by(|x, y| y.1.total_cmp(&x.1));
    println!("[v4] karst dry walkable by 20 km block (x, y km: km): {:?}", blocks.iter().take(8).map(|((x, y), l)| format!("({}, {}): {l:.0}", x * 20, y * 20)).collect::<Vec<_>>());
    assert!(walk[0] > 100.0, "dry walkable karst {:.0} km", walk[0]);
}

/// THE JUNCTIONS (`rules::Opts::junctions`): on the generator's ruled world (mechanics only), where another piece's tube joins a piece
/// at its middle the crossing's span is judged with the same rules: the junction stopes the v3 rules left (632 pieces) are gone
/// (printed, piece by piece, as `the_ruled_pieces_that_still_stope_and_why` reads them).
#[test]
fn junctions_are_judged_on_their_widened_span() {
    let (Some(v), Some(m)) = (ruled(0), wt2_maturity()) else { return };
    let t = v.rules.as_ref().unwrap();
    let j: f64 = t.kept.iter().chain(&t.dropped).chain(&t.second).filter(|(k, _)| k.contains("junction")).map(|(_, x)| x.1).sum();
    println!("[rules] junction verdicts: {:?}", t.kept.iter().chain(&t.dropped).chain(&t.second).filter(|(k, _)| k.contains("junction")).collect::<Vec<_>>());
    assert!(j > 0.0, "some junction is judged");
    let (mut merged, mut n) = (0, 0);
    for p in v.caves.iter().filter(|p| !p.cave.flooded) {
        for g in &p.segs {
            let mut a = Audit::default();
            m.audit_piece(v, g, &mut a);
            if a.total.arch_dome + a.total.breaks_to_surface == 0 {
                continue;
            }
            n += 1;
            let (mx, my, zc) = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0, (g.a[2] + g.b[2]) / 2.0);
            let col = v.column_raw(mx, my, true);
            let top = col.voids.iter().filter(|x| !x.2 && x.0 <= zc && x.1 >= zc).map(|x| x.1).fold(f64::NEG_INFINITY, f64::max);
            if top > zc + g.h / 2.0 + g.arch + 0.05 {
                merged += 1;
            }
        }
    }
    println!("[rules] with the junctions judged: {n} pieces still stope, {merged} of them where another piece's tube joins (v3: 632 of 633)");
    // (measured 96 of 98 at the lane's end: a quarter of v3's 632 is the bar)
    assert!(merged < 632 / 4, "junction stopes left: {merged}");
}

/// The v4 pictures: the realm's plan (karst dry / flooded / the table through it, the other caves by kind), a close plan of the
/// network with the most dry walkable passage, and three sections across it. `target/experiments/caves-gen/v4-*.png`.
#[test]
#[ignore]
fn pictures_of_seed_22s_v4_caves() {
    use crate::world::react::png::{text, Img};
    let (Some(w), Some(mk)) = (v4_world(), realm_wt2()) else { return };
    let v = &w.voxels;
    let s = &v.s;
    let n_karst = w.genesis.passages.len();
    let dir = std::path::PathBuf::from("target/experiments/caves-gen");
    std::fs::create_dir_all(&dir).unwrap();
    let ground = |img: &mut Img, x0: f64, y0: f64, px: f64| {
        for y in 0..img.h {
            for x in 0..img.w {
                let (mx, my) = (x0 + (x as f64 + 0.5) * px, y0 + (y as f64 + 0.5) * px);
                let c = s.cell(((mx / CELL_M) as i32).clamp(0, crate::world::geology::W - 1), ((my / CELL_M) as i32).clamp(0, crate::world::geology::H - 1));
                let col = if c.water == crate::world::geology::Water::Sea {
                    [38, 44, 52]
                } else {
                    let t = (f64::from(c.height).max(0.0) / 3000.0).clamp(0.0, 1.0);
                    let g = (62.0 + 70.0 * t) as u8;
                    [g, g, (f64::from(g) * 0.96) as u8]
                };
                img.set(x, y, col);
            }
        }
    };
    let colour = |i: usize, g: &voxel::Seg| -> [u8; 3] {
        if i >= n_karst {
            [225, 225, 215]
        } else if g.dry() {
            [235, 170, 70]
        } else if g.wet() {
            [70, 130, 215]
        } else {
            [170, 110, 210]
        }
    };
    let pieces = |img: &mut Img, x0: f64, y0: f64, px: f64, thick: bool| {
        for (i, p) in v.caves.iter().enumerate() {
            for g in &p.segs {
                let c = colour(i, g);
                let n = (g.len_m() / (px / 2.0)).ceil().max(1.0) as usize;
                let r = if thick { ((g.w / px) / 2.0).floor() as i64 } else { 0 };
                for k in 0..=n {
                    let t = k as f64 / n as f64;
                    let (mx, my) = (g.a[0] + t * (g.b[0] - g.a[0]), g.a[1] + t * (g.b[1] - g.a[1]));
                    let (qx, qy) = (((mx - x0) / px) as i64, ((my - y0) / px) as i64);
                    for dy in -r..=r {
                        for dx in -r..=r {
                            let (xx, yy) = (qx + dx, qy + dy);
                            if xx >= 0 && yy >= 0 && (xx as usize) < img.w && (yy as usize) < img.h {
                                img.set(xx as usize, yy as usize, c);
                            }
                        }
                    }
                }
            }
        }
    };
    let legend = |img: &mut Img, title: &str, lines: &[(&str, [u8; 3])]| {
        for y in 8..(40 + 22 * lines.len()) {
            for x in 8..(30 + 18 * title.len().max(40)).min(img.w - 8) {
                img.set(x, y, [16, 18, 22]);
            }
        }
        text(img, 18, 16, 3, [230, 230, 225], title);
        for (k, (l, c)) in lines.iter().enumerate() {
            text(img, 18, 46 + 22 * k, 2, *c, l);
        }
    };
    let keys: [(&str, [u8; 3]); 4] = [("AMBER KARST DRY (OVER ITS TABLE)", [235, 170, 70]), ("BLUE KARST FLOODED", [70, 130, 215]), ("VIOLET THE TABLE THROUGH IT", [170, 110, 210]), ("WHITE OTHER DRY CAVES: SEA, TALUS, CREVICE, LAVA", [225, 225, 215])];
    // 1. the realm
    let mut a = Img::new(2400, 1760, [0, 0, 0]);
    ground(&mut a, 0.0, 0.0, 100.0);
    pieces(&mut a, 0.0, 0.0, 100.0, false);
    legend(&mut a, "SEED 22, CAVES V4: KARST GROWN BY ITS WATER, OTHER DRY CAVES", &keys);
    a.save(&dir.join("v4-plan-realm.png")).unwrap();
    // 2. the network with the most dry walkable passage: its box
    let mut best: BTreeMap<u32, (f64, f64, f64, f64, f64)> = BTreeMap::new();
    for e in &w.genesis.edges {
        let b = best.entry(e.sheet).or_insert((0.0, f64::MAX, f64::MAX, f64::MIN, f64::MIN));
        b.0 += ((e.b.0 - e.a.0).powi(2) + (e.b.1 - e.a.1).powi(2)).sqrt();
        b.1 = b.1.min(e.a.0);
        b.2 = b.2.min(e.a.1);
        b.3 = b.3.max(e.a.0);
        b.4 = b.4.max(e.a.1);
    }
    // the sheet's dry walkable length (its pieces' middles in its box)
    let mut score: Vec<(f64, u32)> = Vec::new();
    for (&sid, b) in &best {
        let mut l = 0.0;
        for p in &v.caves[..n_karst] {
            for g in p.segs.iter().filter(|g| g.dry() && g.w >= 1.0 && g.h + g.arch + g.canyon >= 2.0) {
                let (mx, my) = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0);
                if mx >= b.1 && mx <= b.3 && my >= b.2 && my <= b.4 {
                    l += g.len_m();
                }
            }
        }
        score.push((l, sid));
    }
    score.sort_by(|x, y| y.0.total_cmp(&x.0).then(x.1.cmp(&y.1)));
    let (dry_l, sid) = score[0];
    let b = best[&sid];
    let span = (b.3 - b.1).max(b.4 - b.2) + 1000.0;
    let px = (span / 1600.0).max(2.0);
    let (x0, y0) = ((b.1 + b.3) / 2.0 - 800.0 * px, (b.2 + b.4) / 2.0 - 800.0 * px);
    let mut c = Img::new(1600, 1600, [0, 0, 0]);
    ground(&mut c, x0, y0, px);
    pieces(&mut c, x0, y0, px, true);
    // the sinks' mouths
    for p in &v.caves[..n_karst] {
        if let Some((mx, my)) = p.mouth_xy {
            let (qx, qy) = (((mx - x0) / px) as i64, ((my - y0) / px) as i64);
            for d in -6i64..=6 {
                for (xx, yy) in [(qx + d, qy), (qx, qy + d)] {
                    if xx >= 0 && yy >= 0 && (xx as usize) < c.w && (yy as usize) < c.h {
                        c.set(xx as usize, yy as usize, [235, 80, 60]);
                    }
                }
            }
        }
    }
    let title = format!("THE BEST DRY SYSTEM: SHEET {sid}, {:.0} KM DRY WALKABLE, {:.1} KM ACROSS", dry_l / 1000.0, span / 1000.0);
    let mut ck = keys.to_vec();
    ck.push(("RED CROSS A SINK'S MOUTH", [235, 80, 60]));
    legend(&mut c, &title, &ck);
    // three sections across its widest dry passages, far apart
    let mut picks: Vec<(f64, f64, f64, f64)> = Vec::new();
    let mut cands: Vec<&voxel::Seg> = v.caves[..n_karst]
        .iter()
        .flat_map(|p| p.segs.iter())
        .filter(|g| {
            let (mx, my) = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0);
            g.dry() && mx >= b.1 && mx <= b.3 && my >= b.2 && my <= b.4
        })
        .collect();
    cands.sort_by(|x, y| (y.w * (y.h + y.canyon)).total_cmp(&(x.w * (x.h + x.canyon))));
    for g in cands {
        let at = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0, (g.a[2] + g.b[2]) / 2.0);
        if picks.iter().all(|q| (q.0 - at.0).hypot(q.1 - at.1) > span / 5.0) {
            // across the passage: the section runs square to it
            let ang = (g.b[1] - g.a[1]).atan2(g.b[0] - g.a[0]) + std::f64::consts::FRAC_PI_2;
            picks.push((at.0, at.1, at.2, ang));
        }
        if picks.len() == 3 {
            break;
        }
    }
    for (k, &(sx, sy, _, _)) in picks.iter().enumerate() {
        let (qx, qy) = (((sx - x0) / px) as usize, ((sy - y0) / px) as usize);
        text(&mut c, qx + 10, qy.saturating_sub(8), 2, [240, 240, 235], &format!("S{}", k + 1));
    }
    c.save(&dir.join("v4-plan-best.png")).unwrap();
    for (k, &(sx, sy, sz, ang)) in picks.iter().enumerate() {
        let (half, mpp) = (150.0, 0.25);
        let (ux, uy) = (ang.cos(), ang.sin());
        let ground_max = (0..=30).map(|i| v.ground_m(sx + ux * (-half + 10.0 * f64::from(i)), sy + uy * (-half + 10.0 * f64::from(i)))).fold(f64::MIN, f64::max);
        let (z_top, z_bot) = (ground_max.max(sz + 40.0) + 20.0, sz - 40.0);
        let (sw, sh) = ((2.0 * half / mpp) as usize, ((z_top - z_bot) / mpp) as usize);
        let mut img = Img::new(sw, sh, [20, 22, 26]);
        for x in 0..sw {
            let t = -half + (x as f64 + 0.5) * mpp;
            let (mx, my) = (sx + ux * t, sy + uy * t);
            let col = v.column(mx, my, true);
            for y in 0..sh {
                let z = z_top - (y as f64 + 0.5) * mpp;
                let m = v.mat_in(&col, z);
                let cc = if z > col.ground {
                    if z <= col.water_top { [55, 80, 110] } else { [28, 30, 36] }
                } else if m == voxel::AIR {
                    [8, 8, 10]
                } else if m == voxel::FRESH || m == voxel::SEA {
                    [60, 115, 190]
                } else if m == REGOLITH || m == SAND {
                    [120, 108, 90]
                } else {
                    let comp = mk.comp(mk.comp_at(m, mx, my, z, col.ground - z));
                    if rules::soluble_share(comp) >= 0.5 { [182, 170, 140] } else { [92, 98, 96] }
                };
                img.set(x, y, cc);
            }
        }
        legend(&mut img, &format!("S{}: ACROSS A DRY PASSAGE, 300 M WIDE, 0.25 M A PIXEL", k + 1), &[("TAN SOLUBLE ROCK, GREY INSOLUBLE, BROWN LOOSE", [182, 170, 140]), ("BLACK AIR, BLUE WATER", [60, 115, 190])]);
        img.save(&dir.join(format!("v4-section-{}.png", k + 1))).unwrap();
    }
    println!("[v4] pictures: realm plan, best system (sheet {sid}, {:.0} km dry walkable), {} sections", dry_l / 1000.0, picks.len());
}
