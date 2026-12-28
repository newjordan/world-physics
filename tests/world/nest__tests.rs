use super::*;
use crate::world::geology::{at, xy, N};

/// Cells to check: spread over the realm, every lode's cell, and a cell on
/// each side of a few contacts between rocks.
fn sample(s: &Settings) -> Vec<(i32, i32)> {
    let mut out: Vec<(i32, i32)> = (0..N).step_by(911).map(|i| xy(i)).collect();
    for l in &s.lodes {
        out.push((i32::from(l.tile.0), i32::from(l.tile.1)));
    }
    let mut contacts = 0;
    for i in (0..N).step_by(53) {
        let (x, y) = xy(i);
        if x + 1 < W && s.rock_under(x, y, 0) != s.rock_under(x + 1, y, 0) && s.cell(x, y).water == Water::Land {
            out.push((x, y));
            contacts += 1;
            if contacts >= 6 {
                break;
            }
        }
    }
    out
}

fn sum_of(kids: &[Makeup]) -> Makeup {
    let mut t = Makeup::default();
    for k in kids {
        for r in 0..KINDS {
            t.rock[r] += k.rock[r];
        }
        for p in 0..PARTS {
            t.soil[p] += k.soil[p];
        }
        t.depth += k.depth;
        for o in 0..13 {
            t.ore[o] += k.ore[o];
        }
    }
    t
}

fn holds(parent: &Makeup, kids: &[Makeup], what: &str) {
    let n = kids.len() as i64;
    let t = sum_of(kids);
    for r in 0..KINDS {
        assert_eq!(t.rock[r], parent.rock[r] * n, "{what}: {} made or lost", ROCKS[r].name());
    }
    for p in 0..PARTS {
        assert_eq!(t.soil[p], parent.soil[p] * n, "{what}: {} made or lost", PART_NAMES[p]);
    }
    assert_eq!(t.depth, parent.depth * n, "{what}: soil depth made or lost");
    for o in 0..13 {
        assert_eq!(t.ore[o], parent.ore[o] * n, "{what}: {} made or lost", ORES[o].name());
    }
    for (k, m) in kids.iter().enumerate() {
        assert_eq!(m.rock.iter().sum::<i64>(), 1000, "{what} child {k}: rock parts {:?}", m.rock);
        assert_eq!(m.soil.iter().sum::<i64>(), 1000, "{what} child {k}: soil parts {:?}", m.soil);
        assert!(m.rock.iter().chain(m.soil.iter()).chain(m.ore.iter()).all(|&v| v >= 0) && m.depth >= 0, "{what} child {k}: below nothing");
        for r in 0..KINDS {
            assert!(m.rock[r] == 0 || parent.rock[r] > 0, "{what} child {k}: {} from nowhere", ROCKS[r].name());
        }
    }
}

#[test]
fn the_nest_makes_nothing_and_loses_nothing_at_every_level() {
    for seed in [4242, 40] {
        let s = Settings::of(seed);
        for (x, y) in sample(&s) {
            let cell = cell_makeup(&s, x, y);
            assert_eq!(cell.rock.iter().sum::<i64>(), 1000);
            assert_eq!(cell.soil.iter().sum::<i64>(), 1000);
            let ps = plots(&s, x, y);
            let mk: Vec<Makeup> = ps.iter().map(|p| p.makeup).collect();
            holds(&cell, &mk, &format!("seed {seed} cell {x},{y} plots"));
            for (k, pats) in cell_patches(&s, x, y).iter().enumerate().step_by(37) {
                holds(&ps[k].makeup, pats, &format!("seed {seed} cell {x},{y} plot {k} patches"));
            }
        }
    }
}

#[test]
fn no_cell_is_one_rock_and_its_neighbours_rock_lies_along_their_edge() {
    let s = Settings::of(40);
    let mut checked = 0;
    for (x, y) in sample(&s) {
        if !(1..W - 1).contains(&x) || s.cell(x + 1, y).water != Water::Land || s.cell(x, y).water != Water::Land {
            continue;
        }
        let east = own_rock(&s, x + 1, y);
        let west = own_rock(&s, x - 1, y);
        let (north, south) = (own_rock(&s, x, y - 1), own_rock(&s, x, y + 1));
        let mine = own_rock(&s, x, y);
        let cell = cell_makeup(&s, x, y);
        // Never one rock: the main rock leaves room for its companions.
        assert!(*cell.rock.iter().max().unwrap_or(&0) < 1000, "cell {x},{y} is pure");
        // A rock found across the east edge only (not in this cell, nor
        // across any other edge) lies nearer the east edge than the west.
        if let Some(r) = (0..KINDS).find(|&r| east[r] >= 300 && mine[r] == 0 && west[r] == 0 && north[r] == 0 && south[r] == 0) {
            let ps = plots(&s, x, y);
            let side = |col: i32| (0..PLOTS).map(|row| ps[(row * PLOTS + col) as usize].makeup.rock[r]).sum::<i64>();
            assert!(side(PLOTS - 1) > side(0) * 4, "cell {x},{y}: {} by the east edge {} against the west {}", ROCKS[r].name(), side(PLOTS - 1), side(0));
            checked += 1;
        }
    }
    assert!(checked >= 1, "no contact was checked");
}

#[test]
fn stones_go_to_steep_ground_and_lode_ore_to_its_veins() {
    let s = Settings::of(4242);
    let l = s.lodes[0];
    let (x, y) = (i32::from(l.tile.0), i32::from(l.tile.1));
    let ps = plots(&s, x, y);
    // Ore: the richest plot holds far more than the cell's mean.
    let o = l.what as usize;
    let most = ps.iter().map(|p| p.makeup.ore[o]).max().unwrap_or(0);
    let mean = cell_makeup(&s, x, y).ore[o];
    assert!(most >= mean * 4, "lode ore is spread flat: richest plot {most}, mean {mean}");
    // Stones: steep plots carry more than flat ones, over a rough cell.
    let (mut steep, mut flat) = ((0i64, 0i64), (0i64, 0i64));
    for i in (0..N).step_by(97) {
        let (cx, cy) = xy(i);
        if s.cell(cx, cy).water != Water::Land {
            continue;
        }
        for p in plots(&s, cx, cy) {
            if p.slope > 300 {
                steep = (steep.0 + p.makeup.soil[0], steep.1 + 1);
            } else if p.slope < 50 {
                flat = (flat.0 + p.makeup.soil[0], flat.1 + 1);
            }
        }
    }
    assert!(steep.1 > 0 && flat.1 > 0);
    assert!(steep.0 / steep.1 > flat.0 / flat.1, "steep {} stones, flat {}", steep.0 / steep.1, flat.0 / flat.1);
    let _ = at;
}

#[test]
fn the_nest_is_the_same_twice() {
    let s = Settings::of(4242);
    assert_eq!(plots(&s, 144, 104), plots(&s, 144, 104));
    assert_eq!(cell_patches(&s, 144, 104), cell_patches(&s, 144, 104));
}
