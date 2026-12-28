use super::*;

#[test]
fn a_finished_sky_holds_under_newtons_pull() {
    // A cloud like ours, and three seeded skies (the last with a giant of
    // nearly six hundred of our worlds): each followed for a hundred and
    // fifty years, some hundreds to a thousand of its innermost world's
    // years.
    let mut skies = vec![Cosmos::ours(1)];
    skies.extend([4242u32, 7, 14].map(Cosmos::make));
    assert!(skies[3].giants() > 0, "seed 14 no longer has a giant: pick one that does");
    for c in &skies {
        let t = follow(c, 150.0);
        assert!(t.steps > 10_000, "seed {}: only {} steps", c.seed, t.steps);
        assert!(t.drift.abs() < 1e-4, "seed {}: the energy drifted {}", c.seed, t.drift);
        assert!(t.nearest > 3.5, "seed {}: two bodies came within {} reaches", c.seed, t.nearest);
        for (p, b) in t.paths.iter().zip(&c.bodies) {
            assert!(p.stretch() < 0.2 && p.strayed() < 0.05, "seed {}: the {} at {} went from {} to {}", c.seed, b.kind().name(), p.at, p.near, p.far);
        }
        assert!(t.held(), "seed {}", c.seed);
    }
}

#[test]
fn two_bodies_set_too_close_do_not_hold() {
    // The check can fail: move one world to two or three reaches from its
    // neighbour (nearer than that and two worlds share a path and dodge
    // each other; this is the span where they cannot) and follow them
    // through a dozen overtakings. The pair do not keep their paths.
    let mut c = Cosmos::ours(1);
    let k = c.home.index.min(c.bodies.len() - 2);
    c.bodies[k + 1].at = c.bodies[k].at * 1030 / 1000;
    let t = follow(&c, 300.0);
    assert!(!t.held(), "nearest {} drift {}", t.nearest, t.drift);
    assert!(t.nearest < 3.5, "they never came near: {}", t.nearest);
}
