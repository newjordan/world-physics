use super::*;
use crate::world::fluids::Fluids;
use crate::world::settings::Settings;
use crate::world::voxel::{self, Spec, Voxels};

/// A middling limestone mass, Pa.
const LIMESTONE: f64 = 16.0e6;
const G: f64 = 13.19;

#[test]
fn deeper_rooms_are_smaller_and_crushed_rock_opens_none() {
    let shallow = stands(LIMESTONE, 150.0, G).expect("stands");
    let deep = stands(LIMESTONE, 350.0, G).expect("stands");
    assert!(deep.0 < shallow.0, "span {} at 350 m, {} at 150 m", deep.0, shallow.0);
    assert!(deep.1 <= shallow.1);
    assert!(stands(LIMESTONE, 2000.0, G).is_none());
}

#[test]
fn the_halls_stay_in_their_bed_and_hold_no_more_than_recorded() {
    let s = Settings::of(22);
    let f = Fluids::of(&s);
    let before = voxel::passages(&s, &f.caves);
    let (after, rooms, report) = open(before.clone(), |_| LIMESTONE, |_, _| f64::INFINITY, G);
    assert!(report.rooms > 0 && report.opened > 0, "{report:?}");
    assert!(report.opened_m3 <= report.missing_m3 * 1.5, "{report:?}");
    for (a, b) in before.iter().zip(&after) {
        // what was drawn is untouched; only sour dry caves gain pieces
        assert_eq!(a.segs[..], b.segs[..a.segs.len()]);
        if !a.cave.sour || a.cave.flooded {
            assert_eq!(a.segs.len(), b.segs.len());
        }
    }
    for r in &rooms {
        let p = &after[r.cave];
        assert!(r.floor[2] >= p.bot_m - 0.5, "floor {} under the bed {}", r.floor[2], p.bot_m);
        assert!(r.floor[2] + r.height <= p.top_m + 0.5, "roof {} over the bed {}", r.floor[2] + r.height, p.top_m);
    }
}

#[test]
fn a_room_is_air_in_the_voxel_columns() {
    let s = Settings::of(22);
    let plain = Voxels::new(s, Spec::default());
    let (caves, rooms, _) = open(plain.caves.clone(), |_| LIMESTONE, |_, _| f64::INFINITY, G);
    let v = plain.with_caves(caves);
    // the biggest room: air a metre over its floor and half way up
    let r = rooms.iter().max_by(|a, b| a.span.total_cmp(&b.span)).expect("a room");
    let col = v.column(r.floor[0], r.floor[1], true);
    for up in [1.5, 0.5 * r.height] {
        let z = r.floor[2] + up;
        if z < col.ground {
            assert!(col.voids.iter().any(|&(lo, hi, wet)| z >= lo && z <= hi && !wet), "rock at {up} m up a {} m room", r.height);
        }
    }
}

#[test]
fn a_room_keeps_rock_over_it() {
    let s = Settings::of(22);
    let f = Fluids::of(&s);
    // a surface 60 m over the sea everywhere: rooms may open only well under it
    let (_, rooms, _) = open(voxel::passages(&s, &f.caves), |_| LIMESTONE, |_, _| 60.0, G);
    assert!(!rooms.is_empty());
    for r in &rooms {
        assert!(60.0 - (r.floor[2] + r.height) >= 0.4 * r.span, "{} m of rock over a {} m room", 60.0 - r.floor[2] - r.height, r.span);
    }
}

#[test]
fn the_fallen_roof_lies_flat_and_makes_no_needles() {
    let s = Settings::of(22);
    let plain = Voxels::new(s, Spec::default());
    let (_, rooms, _) = open(plain.caves.clone(), |_| LIMESTONE, |_, _| f64::INFINITY, G);
    let r = *rooms.iter().max_by(|a, b| a.span.total_cmp(&b.span)).expect("a room");
    let rubble = Rubble::new(&[r], |_| 1);
    let empty = plain.column(r.floor[0], r.floor[1], false);
    let top = |x: f64, y: f64| {
        let mut col = empty.clone();
        col.ground = f64::INFINITY;
        rubble.fill(&mut col, x, y);
        col.fills.iter().map(|f| f.1 - r.floor[2]).fold(0.0, f64::max)
    };
    let reach = (0.4 * r.span) as i32;
    let (mut needles, mut all) = (0, 0);
    for j in -reach..=reach {
        for i in -reach..=reach {
            let (x, y) = (r.floor[0] + f64::from(i), r.floor[1] + f64::from(j));
            let h = top(x, y);
            let over = |dx: f64, dy: f64| h - top(x + dx, y + dy) > 3.0;
            needles += usize::from((over(2.5, 0.0) && over(-2.5, 0.0)) || (over(0.0, 2.5) && over(0.0, -2.5)));
            all += 1;
        }
    }
    assert!(needles * 100 < all, "{needles} needle columns of {all}");
}
