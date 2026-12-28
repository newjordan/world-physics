use super::*;
use crate::world::geology::ROCKS;
use crate::world::voxel::Seg;

fn mouth_over(from_x: f64, z: f64) -> Passages {
    let cave = Cave { at: (0, 0), bed: 0, rock: ROCKS[0], depth: 50, thick: 10, open: 1, flooded: false, sour: false, mouth: true };
    let seg = Seg { a: [from_x, 0.0, z], b: [from_x + 40.0, 0.0, z], w: 6.0, h: 4.0, canyon: 0.0, arch: 0.0, table: f64::NEG_INFINITY };
    Passages { cave, top_m: 45.0, bot_m: 35.0, runs: Vec::new(), width: 6.0, height: 4.0, segs: vec![seg], standing_from: usize::MAX, void_m3: 1.0, table_m: f64::NEG_INFINITY, mouth_xy: Some((0.0, 0.0)) }
}

#[test]
fn a_shaft_is_cut_only_where_it_lands_in_a_passage() {
    // under it; 300 m away; under it but 20 m below the shaft's foot
    let mut caves = vec![mouth_over(0.0, 40.0)];
    assert_eq!(close_blind_mouths(&mut caves), 0);
    for mut blind in [vec![mouth_over(300.0, 40.0)], vec![mouth_over(0.0, 20.0)]] {
        assert_eq!(close_blind_mouths(&mut blind), 1);
        assert!(!blind[0].cave.mouth);
    }
}
