use super::*;

fn world(seed: u32) -> Voxels {
    Voxels::new(Settings::of(seed), Spec::default())
}

/// At a cell's middle the voxel world's rock is the settings' own, metre by metre, from the surface to 3 km under the
/// basement's top: the four cells' weights are one and nought there, and the correlation reads the cell's own column.
#[test]
fn at_a_cells_middle_the_rock_is_the_settings_own_metre_by_metre() {
    let v = world(40);
    let mut checked = 0usize;
    for y in (3..H - 3).step_by(17) {
        for x in (3..W - 3).step_by(13) {
            let c = v.s.cell(x, y);
            let h = i32::from(c.height);
            let total: i32 = v.s.beds(x, y).iter().map(|b| i32::from(b.thick)).sum();
            let (mx, my) = ((f64::from(x) + 0.5) * CELL_M, (f64::from(y) + 0.5) * CELL_M);
            assert!((v.surface_m(mx, my) - f64::from(h)).abs() < 1e-9, "the surface at ({x}, {y}) is the cell's height");
            for d in 0..(total + 3000) {
                let z = f64::from(h - d) - 0.5;
                let got = v.rock_at(mx, my, z);
                let want = v.s.rock_under(x, y, d + 1);
                assert_eq!(got, want, "cell ({x}, {y}) {d} m down");
                checked += 1;
            }
        }
    }
    println!("[voxel] {checked} metres checked against the settings");
}

/// Between cells a voxel's rock is one its four cells hold: in a bed of theirs, or their basement.
#[test]
fn between_cells_every_rock_is_one_of_the_four_cells() {
    let v = world(40);
    let mut seen = 0usize;
    for y in (5..H - 5).step_by(23) {
        for x in (5..W - 5).step_by(19) {
            for (fx, fy) in [(0.9, 0.2), (0.5, 1.0), (1.3, 0.7)] {
                let (mx, my) = ((f64::from(x) + fx) * CELL_M, (f64::from(y) + fy) * CELL_M);
                let cs = v.corners(mx, my);
                let surf = v.surface_m(mx, my);
                for d in (0..4000).step_by(7) {
                    let z = surf - f64::from(d) - 0.5;
                    let r = v.rock_at(mx, my, z);
                    let held = cs.iter().any(|&((cx, cy), _)| {
                        v.s.beds(cx, cy).iter().any(|b| b.rock == r) || (0..12_000).step_by(25).any(|dd| v.s.rock_under(cx, cy, dd) == r)
                    });
                    assert!(held, "({mx}, {my}) at {z} m: {r:?} is in none of its four cells");
                    seen += 1;
                }
            }
        }
    }
    println!("[voxel] {seen} points between cells checked");
}

/// A chunk is the same every time it is made; sea water stands only at or under today's sea; the top solid voxel of a
/// dry cell's middle (no river, cave or lake there) is the voxel its height falls in.
#[test]
fn chunks_are_the_same_every_time_and_the_ground_stands_at_its_height() {
    let v = world(40);
    let n = CHUNK as i32;
    let vox = v.spec.vox_m;
    let mut cols = 0usize;
    let plain: Vec<(i32, i32)> = (0..W * H)
        .map(|i| (i % W, i / W))
        .filter(|&(x, y)| x > 2 && y > 2 && x < W - 3 && y < H - 3 && v.s.cell(x, y).water == Water::Land)
        .filter(|&(x, y)| !v.reaches.iter().any(|r| (r.from.0 - x).abs() <= 1 && (r.from.1 - y).abs() <= 1))
        .filter(|&(x, y)| !v.caves.iter().any(|p| (p.cave.at.0 - x).abs() <= 1 && (p.cave.at.1 - y).abs() <= 1))
        .step_by(7)
        .take(12)
        .collect();
    println!("[voxel] plain columns: {plain:?}");
    for (x, y) in plain {
        let (mx, my) = ((f64::from(x) + 0.5) * CELL_M, (f64::from(y) + 0.5) * CELL_M);
        let (vx, vy) = ((mx / vox).floor() as i32, (my / vox).floor() as i32);
        // the surface at the voxel's own middle (a few metres off the cell's, where the ground slopes)
        let (vmx, vmy, _) = v.metres(vx, vy, 0);
        let h = v.surface_m(vmx, vmy);
        let vz = v.z_of(h);
        let (cx, cy, cz) = (vx.div_euclid(n), vy.div_euclid(n), vz.div_euclid(n));
        let a = v.chunk(cx, cy, cz);
        let b = v.chunk(cx, cy, cz);
        assert_eq!(a, b, "the chunk at ({cx}, {cy}, {cz}) is made the same twice");
        for (k, &m) in a.mats.iter().enumerate() {
            if m == SEA {
                let lz = (k / (CHUNK * CHUNK)) as i32;
                let (_, _, z) = v.metres(0, 0, cz * n + lz);
                assert!(z <= vox, "sea at {z} m");
            }
        }
        let riverless = !v.reaches.iter().any(|r| r.from == (x, y) || r.to == (x, y));
        let caveless = !v.caves.iter().any(|p| p.cave.at == (x, y));
        if !riverless || !caveless || v.s.cell(x, y).water != Water::Land {
            println!("[voxel] ({x}, {y}): river {} cave {} water {:?}: not a plain column", !riverless, !caveless, v.s.cell(x, y).water);
            continue;
        }
        // the voxel whose middle is the highest under the surface is solid, the one above it is not
        let top = (0..n * 4).rev().find(|&dz| {
            let z = cz * n - n + dz;
            let (_, _, zm) = v.metres(vx, vy, z);
            zm <= h
        });
        if let Some(dz) = top {
            let z = cz * n - n + dz;
            let ch = v.chunk(cx, cy, z.div_euclid(n));
            let m = ch.get(vx.rem_euclid(n) as usize, vy.rem_euclid(n) as usize, z.rem_euclid(n) as usize);
            assert!(is_solid(m), "({x}, {y}): the voxel under the surface {h} m is solid");
            let z1 = z + 1;
            let ch1 = v.chunk(cx, cy, z1.div_euclid(n));
            let m1 = ch1.get(vx.rem_euclid(n) as usize, vy.rem_euclid(n) as usize, z1.rem_euclid(n) as usize);
            assert!(!is_solid(m1), "({x}, {y}): the voxel over the surface is open");
            cols += 1;
        }
    }
    assert!(cols >= 6, "at least six plain columns checked, {cols}");
}

/// The caves' void: the voxels a cave's passages open under its cell hold the open share of its band the fluids gave
/// (`open` per thousand of the band under the square kilometre), to the voxels' grain and the runs' overlap at the
/// middle. Printed per cave; held within a quarter.
#[test]
fn a_caves_void_is_its_networks() {
    // The network's void (`Passages::void_m3`, tubes and canyons along its pieces) against the union of its own
    // cross-sections summed over a 1 m grid: the pieces overlap at their joints and bends, so the union is a little less.
    let v = Voxels::new(Settings::of(40), Spec { vox_m: 2.0, z_floor_m: -6000.0 });
    println!("[voxel] seed 40: {} caves, {} river reaches", v.caves.len(), v.reaches.len());
    assert!(!v.caves.is_empty(), "seed 40 has caves");
    let mut tested = 0;
    for p in v.caves.iter().filter(|p| !p.cave.mouth).step_by(97).take(6) {
        let (mut x0, mut y0, mut x1, mut y1) = (f64::MAX, f64::MAX, f64::MIN, f64::MIN);
        for g in &p.segs {
            for e in [g.a, g.b] {
                x0 = x0.min(e[0] - g.w);
                y0 = y0.min(e[1] - g.w);
                x1 = x1.max(e[0] + g.w);
                y1 = y1.max(e[1] + g.w);
            }
        }
        let mut sum = 0.0;
        let mut y = y0 + 0.5;
        while y < y1 {
            let mut x = x0 + 0.5;
            while x < x1 {
                let mut iv: Vec<(f64, f64, bool)> = cave_span(p, x, y, 1.0e9);
                iv.sort_by(|a, b| a.0.total_cmp(&b.0));
                let (mut lo, mut hi) = (f64::NAN, f64::NAN);
                for (a, b, _) in iv {
                    if hi.is_nan() || a > hi {
                        if !hi.is_nan() {
                            sum += hi - lo;
                        }
                        lo = a;
                        hi = b;
                    } else {
                        hi = hi.max(b);
                    }
                }
                if !hi.is_nan() {
                    sum += hi - lo;
                }
                x += 1.0;
            }
            y += 1.0;
        }
        let ratio = sum / p.void_m3;
        println!("[voxel] cave at {:?}: {} pieces, network void {:.3e} m3, the union of its sections {:.3e} m3 (x{ratio:.3})", p.cave.at, p.segs.len(), p.void_m3, sum);
        assert!((0.8..=1.02).contains(&ratio), "the union is the network's void less its overlaps: x{ratio:.3}");
        // the voxels down the middle of each trunk piece are open from its floor to its roof (to within a voxel)
        for g in p.segs.iter().step_by(7) {
            let (mx, my) = ((g.a[0] + g.b[0]) / 2.0, (g.a[1] + g.b[1]) / 2.0);
            let zc = (g.a[2] + g.b[2]) / 2.0;
            let col = v.column(mx, my, true);
            let open_mid = !is_solid(v.mat_in(&col, zc));
            let ground = col.ground;
            if zc < ground - 2.0 * v.spec.vox_m {
                assert!(open_mid, "cave {:?}: the passage's middle at {zc:.1} m is open", p.cave.at);
            }
        }
        tested += 1;
    }
    assert!(tested >= 4, "{tested} caves tested");
}

#[test]
fn the_rivers_cut_by_their_discharge() {
    let v = world(40);
    assert!(!v.reaches.is_empty(), "seed 40 has rivers");
    for r in &v.reaches {
        assert_eq!(v.s.cell(r.from.0, r.from.1).water, Water::Land, "a reach starts on land");
        assert!((r.width - W_ANCHOR * (r.q / Q_ANCHOR).sqrt()).abs() < 1e-9);
        assert!(r.depth > 0.0 && r.width >= 0.5);
    }
    let big = v.reaches.iter().max_by(|a, b| a.q.total_cmp(&b.q)).expect("a reach");
    println!("[voxel] {} reaches; the largest at {:?}: Q {:.1} m3/s, {:.1} m wide, {:.2} m deep", v.reaches.len(), big.from, big.q, big.width, big.depth);
}

#[test]
fn nothing_the_maturing_laid_stands_in_a_standing_room() {
    let plain = Voxels::new(crate::world::settings::Settings::of(22), Spec::default());
    let (caves, rooms, _) = crate::world::halls::open(plain.caves.clone(), |_| 16.0e6, |_, _| f64::INFINITY, 13.19);
    let v = plain.with_caves(caves);
    let r = rooms.iter().max_by(|a, b| a.span.total_cmp(&b.span)).expect("a room");
    let mut col = v.column_to_mature(r.floor[0], r.floor[1]);
    let floor = r.floor[2];
    // one bank left hanging in the room, one heap standing on its floor
    col.fills.push((floor + 3.0, floor + 7.0, 9));
    col.fills.push((floor - 2.0, floor + 5.0, 9));
    v.clear_rooms(r.floor[0], r.floor[1], &mut col);
    assert!(col.fills.iter().all(|f| f.1 <= floor + 1.0), "{:?} in a room with its floor at {floor}", col.fills);
}
