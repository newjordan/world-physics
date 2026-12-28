use super::*;

#[test]
fn the_window_is_the_last_epoch_by_default_and_every_epoch_only_when_asked() {
    let s = Set::default();
    assert!(s.on && !s.every_epoch);
    let active: Vec<usize> = (0..24).filter(|&t| s.active(t, 24)).collect();
    assert_eq!(active, vec![23], "the present is the last epoch");
    let every = Set { every_epoch: true, ..s };
    assert_eq!((0..24).filter(|&t| every.active(t, 24)).count(), 24);
    let off = Set { on: false, every_epoch: true, ..s };
    assert!((0..24).all(|t| !off.active(t, 24)));
}

#[test]
fn the_cut_is_a_whole_number_of_steps_and_the_window_is_what_is_left() {
    // the realm's own: 400 steps of 20 Myr, a 1 Myr window is the last 20 steps exactly
    let k = cut_step(400, 20.0e6, 1.0e6).expect("a cut");
    assert_eq!(k, 380);
    assert!((window_of_cut(400, 20.0e6, k) - 1.0e6).abs() < 1.0e-6);
    // a window of 0, of the whole epoch or more, or an epoch of one step: no cut
    assert_eq!(cut_step(400, 20.0e6, 0.0), None);
    assert_eq!(cut_step(400, 20.0e6, 20.0e6), None);
    assert_eq!(cut_step(400, 20.0e6, 30.0e6), None);
    assert_eq!(cut_step(1, 20.0e6, 1.0e6), None);
    // a window under half a step rounds to no window
    assert_eq!(cut_step(400, 20.0e6, 1.0e4), None);
    // the window, rounded to a step, never strays more than half a step from what was asked
    for w in [0.5e6, 1.0e6, 1.3e6, 2.0e6] {
        let k = cut_step(400, 20.0e6, w).expect("a cut");
        assert!((window_of_cut(400, 20.0e6, k) - w).abs() <= 0.5 * 20.0e6 / 400.0 + 1.0e-6, "{w}");
    }
}

#[test]
fn the_water_tables_window_is_at_most_half_the_epoch() {
    let s = Set::default();
    assert_eq!(s.table_years(20.0e6), 1.0e6);
    assert_eq!(s.table_years(1.0e6), 0.5e6);
    assert_eq!(Set { window_years: 0.0, ..s }.table_years(20.0e6), 0.0);
}

#[test]
fn lerp_is_exact_at_its_ends() {
    for (a, b) in [(0.1, 0.7), (-3.3, 1.0e-9), (123456.789, 98765.4321)] {
        assert_eq!(lerp(a, b, 0.0), a);
        assert_eq!(lerp(a, b, 1.0), b);
        let m = lerp(a, b, 0.25);
        assert!((m - (0.75 * a + 0.25 * b)).abs() <= 1.0e-12 * (a.abs() + b.abs()));
    }
}
