use super::*;
use crate::world::geology::xy;

const SEEDS: [u32; 3] = [4242, 7, 19];

#[test]
fn the_settings_answer_exactly_as_the_simulation_does() {
    for seed in SEEDS {
        let g = Geology::of(seed);
        let e = Ecology::of(&g);
        // Cut, turned to bytes and read back: what a guest or a saved
        // realm would hold.
        let s = Settings::open(&Settings::cut(&g, &e).expect("the world fits").bytes()).expect("the bytes read back");
        assert_eq!(s.seed, seed);
        assert_eq!(s.air, e.air);
        assert_eq!((s.water, s.growth), (e.water, e.book));
        for i in 0..N {
            let (x, y) = xy(i);
            let c = s.cell(x, y);
            // The ground.
            assert_eq!(i32::from(c.height), g.height(i) - g.sea, "seed {seed} cell {i}");
            assert_eq!((c.water, c.province), (g.water[i], g.province_at(x, y)), "seed {seed} cell {i}");
            assert_eq!(i32::from(c.level), g.level[i] - g.sea, "seed {seed} cell {i}");
            assert_eq!(s.down(x, y).map(|(dx, dy)| at(dx, dy) as u32), (g.down[i] != NONE).then_some(g.down[i]), "seed {seed} cell {i}");
            assert_eq!(s.beds(x, y).len(), g.cols[i].len(), "seed {seed} cell {i}");
            for (bed, unit) in s.beds(x, y).iter().zip(&g.cols[i]) {
                assert_eq!((bed.rock, i32::from(bed.thick), bed.age), (unit.rock, unit.thick, unit.age), "seed {seed} cell {i}");
            }
            // The air, the water and the living ground.
            assert_eq!((i32::from(c.warm), i32::from(c.swing), c.months), (e.warm[i], e.swing[i], e.months[i]), "seed {seed} cell {i}");
            assert_eq!((i32::from(c.rain), i32::from(c.thirst), i32::from(c.drunk)), (e.rain[i], e.thirst[i], e.drunk[i]), "seed {seed} cell {i}");
            assert_eq!((i64::from(c.river), i32::from(c.wind), i32::from(c.table)), (e.river[i], e.wind[i], e.table[i]), "seed {seed} cell {i}");
            assert_eq!((c.soil, i32::from(c.earth), i32::from(c.rich)), (e.soil[i], e.earth[i], e.rich[i]), "seed {seed} cell {i}");
            assert_eq!((i32::from(c.growth), c.cover), (e.growth[i], e.cover[i]), "seed {seed} cell {i}");
            assert_eq!(s.under(x, y), e.under(&g, i), "seed {seed} cell {i}");
            // The rock under it, on every thirteenth strata layer down to
            // the deepest, and at odd depths between the layers.
            for layer in (0..=1000u16).step_by(13) {
                assert_eq!(s.rock_of_layer(x, y, layer), g.rock_of_layer(x, y, layer), "seed {seed} cell {i} layer {layer}");
            }
            if i % 7 == 0 {
                for depth in (0..10_000).step_by(37) {
                    assert_eq!(s.rock_under(x, y, depth), g.rock_under(x, y, depth), "seed {seed} cell {i} at {depth} m");
                }
                // And what each of those layers is like.
                for layer in (0..=1000u16).step_by(13) {
                    assert_eq!(s.deep(x, y, layer), e.deep(&g, x, y, layer), "seed {seed} cell {i} layer {layer}");
                }
            }
        }
        // The things worth finding.
        assert_eq!(s.lodes.len(), g.lodes.len());
        for (a, b) in s.lodes.iter().zip(&g.lodes) {
            assert_eq!((a.what, i32::from(a.tile.0), i32::from(a.tile.1)), (b.what, b.tile.0, b.tile.1), "seed {seed}");
        }
        assert_eq!(s.gems.len(), g.gems.len());
        for (a, b) in s.gems.iter().zip(&g.gems) {
            assert_eq!((a.what, i32::from(a.tile.0), i32::from(a.tile.1)), (b.gem, b.tile.0, b.tile.1), "seed {seed}");
        }
        assert_eq!((s.vents.len(), s.craters.len()), (g.vents.len(), g.craters.len()));
        assert_eq!(s.will(), g.will, "seed {seed}: the settings keep the will's dice");
    }
}

#[test]
fn the_settings_are_locked() {
    let seed = 4242;
    let s = Settings::of(seed);
    let bytes = s.bytes();
    // The same seed locks to the same bytes and the same seal, every time.
    let again = Settings::lock(seed).expect("the world fits");
    assert_eq!(again.seal, s.seal);
    assert_eq!(again.bytes(), bytes);
    assert_eq!(Settings::open(&bytes).expect("the bytes read back"), *s);
    // Another world has another seal.
    assert_ne!(Settings::of(7).seal, s.seal);
    // The rules they were locked under are written in them.
    assert_eq!(s.rules, Rules::NOW);
    assert_eq!((s.rules.chaos, s.rules.layer_m, s.rules.cell_m), (30, 10, 1000));
    // Small: under 3.3 megabytes for a realm of forty thousand square
    // kilometres, ten kilometres deep. (Was 3.2 until the caves' old
    // water-table levels were kept, some 14,000 of them at seven bytes:
    // 3.23 MB for this world.)
    assert!(bytes.len() < 3_300_000, "{} bytes", bytes.len());

    // Changed by one bit anywhere, they are refused.
    for at in [0, 5, 40, 300, bytes.len() / 3, bytes.len() / 2, bytes.len() - 9, bytes.len() - 1] {
        let mut bad = bytes.clone();
        bad[at] ^= 0x10;
        assert!(Settings::open(&bad).is_err(), "a change at byte {at} was let through");
    }
    // Cut short, they are refused.
    for len in [0, 3, 11, 100, bytes.len() / 2, bytes.len() - 1] {
        assert!(Settings::open(&bytes[..len]).is_err(), "{len} bytes of them were let through");
    }
    // Settings of another form are refused, even with a true seal on
    // them: old settings are never read as new.
    let mut other = bytes[..bytes.len() - 8].to_vec();
    other[4] = other[4].wrapping_add(1);
    let seal = seal_of(&other);
    other.extend_from_slice(&seal.to_le_bytes());
    assert_eq!(Settings::open(&other).err(), Some("THE SETTINGS ARE OF ANOTHER FORM"));
}

#[test]
fn a_bad_count_in_the_bytes_cannot_run_the_reader_off_the_end() {
    // A true seal over bytes that claim a thousand million beds.
    let s = Settings::of(4242);
    let mut body = s.bytes();
    body.truncate(body.len() - 8);
    // The count of plates stands right after the mark, the rules, the two
    // seeds, the world and the air.
    let at = 4 + 7 * 2 + 8 + 12 * 4 + 11 * 4;
    body[at..at + 4].copy_from_slice(&1_000_000_000u32.to_le_bytes());
    let seal = seal_of(&body);
    body.extend_from_slice(&seal.to_le_bytes());
    assert_eq!(Settings::open(&body).err(), Some("THE SETTINGS ARE CUT SHORT"));
}
