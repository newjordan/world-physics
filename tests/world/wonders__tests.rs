use super::*;
use crate::world::ecology::Ecology;

#[test]
fn wonders_are_where_their_making_left_them() {
    for seed in [4242, 7, 16] {
        let g = Geology::of(seed);
        let e = Ecology::of(&g);
        let found = wonders(&g, &e);
        for w in &found {
            let i = at(w.at.0, w.at.1);
            assert_eq!(g.water[i], Water::Land, "seed {seed}: {w:?} is not on land");
            match w.kind {
                Kind::Valley => assert!(g.ice[i] >= 200 && w.relief >= 600, "seed {seed}: {w:?}"),
                Kind::Falls => assert!(w.fall >= 200 && e.river[i] >= STREAM, "seed {seed}: {w:?}"),
                Kind::Canyon => assert!(w.relief >= 450 && e.river[i] >= 3 * STREAM, "seed {seed}: {w:?}"),
                Kind::Mesas => assert!(e.rain[i] <= 450 && e.warm[i] >= 50, "seed {seed}: {w:?}"),
                Kind::Springs => assert!(e.melt[i], "seed {seed}: {w:?}"),
                Kind::RedRock => assert!(e.rain[i] <= 450 && e.warm[i] >= 50 && w.relief >= 400, "seed {seed}: {w:?}"),
            }
        }
        // No two kept wonders crowd each other.
        for (a, w) in found.iter().enumerate() {
            for v in &found[a + 1..] {
                assert!((v.at.0 - w.at.0).abs().max((v.at.1 - w.at.1).abs()) > 8, "seed {seed}: {w:?} and {v:?}");
            }
        }
        // Best first.
        assert!(found.windows(2).all(|p| p[0].score >= p[1].score), "seed {seed}");
    }
}
