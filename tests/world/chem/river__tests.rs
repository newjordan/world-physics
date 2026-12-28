use super::*;

// A river is a row of cells on a map `w` wide: cell x of row 0, draining to x - 1, the sea at x = 0.
// Run: cd target/planet-cache/geolab && CARGO_TARGET_DIR=target/planet-cache/geolab-target-river cargo test --offline --release --lib chem::river -- --nocapture

/// A straight river of `n` land cells (cell 0 of the row is the sea, cell 1 the mouth) rising `slope` m per km upstream from a mouth `step_m` m
/// over the sea, on a map of `n + 1` by 1 cells. Returns the heights, the cell each drains to and the areas.
fn row(n: usize, slope: f64, step_m: f64) -> (Vec<i16>, Vec<u32>, Vec<u32>) {
    let height: Vec<i16> = (0..=n).map(|x| if x == 0 { 0 } else { (step_m + slope * (x as f64 - 1.0)).round() as i16 }).collect();
    let down: Vec<u32> = (0..=n).map(|x| if x == 0 { NO_CELL } else { x as u32 - 1 }).collect();
    let area: Vec<u32> = (0..=n).map(|x| if x == 0 { 0 } else { (n - x + 1) as u32 }).collect();
    (height, down, area)
}

fn net<'a>(w: usize, height: &'a [i16], down: &'a [u32], area: &'a [u32], skip: &'a [bool]) -> Net<'a> {
    Net { w, h: 1, height, down, area_km2: area, skip }
}

#[test]
fn the_order_puts_every_cell_after_the_one_it_drains_to() {
    let (h, d, a) = row(30, 5.0, 3.0);
    let skip = vec![false; h.len()];
    let n = net(h.len(), &h, &d, &a, &skip);
    let ord = n.downstream_order();
    assert_eq!(ord.len(), 30, "every land cell is in the order, the sea is not");
    let mut at = vec![usize::MAX; h.len()];
    for (k, &i) in ord.iter().enumerate() {
        at[i as usize] = k;
    }
    for i in 1..h.len() {
        let dn = d[i] as usize;
        if dn != 0 {
            assert!(at[dn] < at[i], "cell {i} comes before the cell {dn} it drains to");
        }
    }
}

#[test]
fn a_filled_hollow_stands_at_its_lip() {
    // heights 0 | 10 4 12 20: the cell of 4 is a hollow under its downstream neighbour's 10 (it drains down and cannot: the order is fixed by `down`)
    let h: Vec<i16> = vec![0, 10, 4, 12, 20];
    let d: Vec<u32> = vec![NO_CELL, 0, 1, 2, 3];
    let a: Vec<u32> = vec![0, 4, 3, 2, 1];
    let skip = vec![false; 5];
    let n = net(5, &h, &d, &a, &skip);
    let ord = n.downstream_order();
    let lv = filled(&n, &ord);
    assert_eq!(lv[1], 10.0);
    assert_eq!(lv[2], 10.0, "the hollow fills to the lip of the cell it drains over");
    assert_eq!(lv[3], 12.0);
    assert_eq!(lv[4], 20.0);
}

#[test]
fn the_implicit_step_solves_its_own_equation_for_every_exponent() {
    for &n in &[0.5, 1.0, 1.5, 2.0, 3.0] {
        for &f in &[1.0e-6, 0.01, 1.0, 100.0, 1.0e6] {
            for &y0 in &[0.001, 1.0, 250.0, 9000.0] {
                let y = implicit_height(y0, f, n);
                assert!(y >= 0.0 && y <= y0 + 1e-12, "n {n} f {f} y0 {y0}: {y}");
                let r = y + f * pow(y, n) - y0;
                assert!(r.abs() <= 1.0e-9 * y0.max(1.0), "n {n} f {f} y0 {y0}: residual {r}");
            }
        }
    }
    assert_eq!(implicit_height(5.0, 0.0, 2.0), 5.0, "no coefficient, no incision");
    assert_eq!(implicit_height(-3.0, 1.0, 1.0), 0.0, "no height over the next cell, nothing to cut");
}

#[test]
fn the_front_of_a_fall_is_where_the_celerity_puts_it() {
    let n_cells = 400;
    let (h, d, a) = row(n_cells, 0.0, 200.0);
    let skip = vec![false; h.len()];
    let net = net(h.len(), &h, &d, &a, &skip);
    let ord = net.downstream_order();
    let level = filled(&net, &ord);
    let depth = vec![0.0f32; h.len()];
    let z0 = start_bed(&net, &ord, &level, &depth);
    // K A^m = 0.1 m/yr: a front travels 100 km in 1 Myr (100 cells of 1 km)
    let c_m_yr = 0.1;
    let ka: Vec<f64> = (0..h.len()).map(|i| if i == 0 { 0.0 } else { c_m_yr / 1000.0 }).collect();
    let mut z = z0.clone();
    incise(&net, &ord, &ka, 1.0, 1.0e6, 4000, &mut z);
    // the bed is graded to the sea behind the front (z close to 0 near the mouth) and untouched beyond it, which is 100 km up
    assert!(z[1] < 1.0, "the mouth is cut to the sea: {}", z[1]);
    assert!((z[300] - z0[300]).abs() < 1e-9, "the bed beyond the front is not touched");
    let front = (1..h.len()).find(|&i| z[i] > 0.5 * z0[i]).expect("a front");
    assert!((front as f64 - 100.0).abs() <= 3.0, "the front is at cell {front}, not 100 (C t = 100 km)");
    // and the arrival time of the diagnostic puts that cell at 1 Myr
    let tau = arrival_years(&net, &ord, &ka);
    assert!((tau[100] - 1.0e6).abs() < 2.0e4, "the arrival time of cell 100 is {}", tau[100]);
    // nothing is ever cut above the start or under the sea
    for i in 1..h.len() {
        assert!(z[i] <= z0[i] + 1e-9 && z[i] >= 0.0);
        if i > 1 {
            assert!(z[i] >= z[i - 1] - 1e-9, "the bed rises upstream");
        }
    }
}

#[test]
fn a_graded_bed_is_not_cut_and_a_flat_filled_hollow_is_not_cut() {
    let (h, d, a) = row(50, 0.0, 0.0);
    let skip = vec![false; h.len()];
    let net = net(h.len(), &h, &d, &a, &skip);
    // heights 1 m everywhere over a sea at 0: the mouth cell stands a metre over the sea
    let ord = net.downstream_order();
    let level = filled(&net, &ord);
    let z0 = start_bed(&net, &ord, &level, &vec![0.0f32; h.len()]);
    let mut z = z0.clone();
    let ka: Vec<f64> = (0..h.len()).map(|i| if i == 0 { 0.0 } else { 1.0e-4 }).collect();
    incise(&net, &ord, &ka, 1.0, 5.0e6, 500, &mut z);
    // the flat river (1 m everywhere) is cut at the mouth only, and all of it down toward the sea's 0 at the mouth's metre
    assert!(z.iter().all(|&x| (0.0..=1.0 + 1e-9).contains(&x)));
}

#[test]
fn a_power_fit_returns_the_law_it_was_given() {
    let pts: Vec<(f64, f64)> = (1..40).map(|k| (f64::from(k) * 3.0, 1.27 * pow(f64::from(k) * 3.0, 0.6))).collect();
    let (c, h, r2) = power_fit(&pts).expect("a fit");
    assert!((c - 1.27).abs() < 1e-9 && (h - 0.6).abs() < 1e-9 && (r2 - 1.0).abs() < 1e-12);
    assert!(power_fit(&pts[..2]).is_none());
}

#[test]
fn the_main_stream_is_the_longest_chain_and_a_canyon_is_a_connected_chain_over_its_limit() {
    // a Y: two branches (3 and 5 cells) join at cell 10, which runs 4 cells to the sea
    //   1 -- 2 -- 3 -- 4 -- sea at 0 ; branch A: 5, 6 -> 3 ; branch B: 7, 8, 9 -> 5? keep it simple: A = 5 -> 6 -> 3, B = 7 -> 8 -> 9 -> 10 -> 4
    let h: Vec<i16> = vec![0, 5, 9, 14, 20, 30, 40, 25, 35, 45, 55];
    let d: Vec<u32> = vec![NO_CELL, 0, 1, 2, 3, 4, 5, 3, 7, 8, 9];
    // chains: 1<-2<-3<-4<-5<-6 ; 3<-7<-8<-9<-10 (7 drains to 3)
    let d = {
        let mut d = d;
        d[4] = 3;
        d[5] = 4;
        d[6] = 5;
        d[7] = 3;
        d[8] = 7;
        d[9] = 8;
        d[10] = 9;
        d
    };
    let mut a = vec![0u32; 11];
    for i in [10usize, 9, 8, 7, 6, 5, 4, 3, 2, 1] {
        a[i] += 1;
        let dn = d[i] as usize;
        if dn != 0 {
            a[dn] += a[i];
        }
    }
    let skip = vec![false; 11];
    let n = net(11, &h, &d, &a, &skip);
    let ord = n.downstream_order();
    let main = main_stream_km(&n, &ord);
    assert!((main[3] - 4.0).abs() < 1e-6, "the longest chain above cell 3 is 10-9-8-7-3: {}", main[3]);
    let depth: Vec<f32> = (0..11).map(|i| if [1, 2, 3, 7, 8].contains(&i) { 500.0 + 10.0 * i as f32 } else { 50.0 }).collect();
    let carved = vec![150.0f32; 11];
    let c = canyons(&n, &ord, &depth, &carved, 200.0);
    assert_eq!(c.len(), 1, "one connected canyon");
    assert_eq!(c[0].cells, 5);
    assert_eq!((c[0].x_km, c[0].area_km2 > 0), (8, true), "the deepest cell is cell 8");
    assert_eq!(c[0].depth_m, 580.0);
    assert!((c[0].length_km - 5.0).abs() < 1e-6, "the main stem inside: 8-7-3-2-1, five cells of a km, is {} km", c[0].length_km);
}

// ---------------------------------------------------------------------------
// The rocks of the cut (`Strata`, `incise_layered`)
// ---------------------------------------------------------------------------

/// A river of `cells` cells over a sea at 0 (cell x of the row stands `height(x)` m high and drains to x - 1), cut through the rocks `rocks(x)` gives it, top down.
fn layered(cells: usize, height: impl Fn(usize) -> i16, rocks: impl Fn(usize) -> Vec<Stratum>, steps: usize, years: f64) -> Vec<f64> {
    let h: Vec<i16> = (0..=cells).map(|x| if x == 0 { 0 } else { height(x) }).collect();
    let d: Vec<u32> = (0..=cells).map(|x| if x == 0 { NO_CELL } else { x as u32 - 1 }).collect();
    let a: Vec<u32> = (0..=cells).map(|x| if x == 0 { 0 } else { (cells - x + 1) as u32 }).collect();
    let skip = vec![false; h.len()];
    let net = net(h.len(), &h, &d, &a, &skip);
    let ord = net.downstream_order();
    let mut st = Strata::new(h.len());
    for i in 1..=cells {
        st.set(i, &rocks(i));
    }
    let mut z: Vec<f64> = h.iter().map(|&x| f64::from(x)).collect();
    incise_layered(&net, &ord, &st, &[], 1.0, years, steps, &mut z);
    z
}

fn rock(floor_m: f64, ka: f64) -> Stratum {
    Stratum { floor_m, ka, lith: Lith::Crystalline }
}

#[test]
fn a_cell_of_one_rock_is_cut_as_incise_cuts_it_to_the_bit() {
    // a river of 60 cells rising 8 m a km from a mouth 40 m over the sea, a different constant in every cell, one rock each
    let (h, d, a) = row(60, 8.0, 40.0);
    let skip = vec![false; h.len()];
    let net = net(h.len(), &h, &d, &a, &skip);
    let ord = net.downstream_order();
    let level = filled(&net, &ord);
    let z0 = start_bed(&net, &ord, &level, &vec![0.0f32; h.len()]);
    let ka: Vec<f64> = (0..h.len()).map(|i| if i == 0 { 0.0 } else { 1.0e-7 * (1.0 + (i % 7) as f64 * 3.1) }).collect();
    for &n in &[1.0, 1.7] {
        let mut z_old = z0.clone();
        incise(&net, &ord, &ka, n, 2.0e7, 100, &mut z_old);
        let mut st = Strata::new(h.len());
        for i in 1..h.len() {
            st.set(i, &[rock(f64::NEG_INFINITY, ka[i])]);
        }
        let mut z_new = z0.clone();
        incise_layered(&net, &ord, &st, &[], n, 2.0e7, 100, &mut z_new);
        assert_eq!(z_old, z_new, "n {n}: one rock to a cell is the solver as it was");
        // and a cell whose first rock is thick enough that the cut never leaves it: the floor is never reached, the same bits
        let mut st2 = Strata::new(h.len());
        for i in 1..h.len() {
            st2.set(i, &[rock(-1.0e6, ka[i]), rock(f64::NEG_INFINITY, ka[i] * 1000.0)]);
        }
        let mut z_deep = z0.clone();
        incise_layered(&net, &ord, &st2, &[], n, 2.0e7, 100, &mut z_deep);
        assert_eq!(z_old, z_deep, "n {n}: a floor the cut never reaches changes nothing");
    }
}

#[test]
fn a_cut_from_a_weak_rock_into_a_strong_one_spends_its_time_in_each_as_the_law_does() {
    // one cell 400 m over the sea: 100 m of weak rock (ka1 = 1e-5 /yr), then strong (ka2 = 2e-7 /yr), over T = 1 Myr. For n = 1 the continuous law dy/dt = -ka y takes
    // t1 = ln(400 / 300) / ka1 to cut the weak rock and leaves y = 300 exp(-ka2 (T - t1)) in the strong.
    let (ka1, ka2, t) = (1.0e-5, 2.0e-7, 1.0e6);
    let rocks = |_| vec![rock(300.0, ka1), rock(f64::NEG_INFINITY, ka2)];
    let t1 = (400.0f64 / 300.0).ln() / ka1;
    let exact = 300.0 * (-ka2 * (t - t1)).exp();
    let fine = layered(1, |_| 400, rocks, 20_000, t)[1];
    assert!((fine - exact).abs() < 0.002 * exact, "20,000 steps: the bed ends {fine} m over the sea, the law's {exact}");
    // the solver as it is run (100 steps) is first order: a few percent of it
    let coarse = layered(1, |_| 400, rocks, 100, t)[1];
    assert!((coarse - exact).abs() < 0.03 * exact, "100 steps: {coarse} against {exact}");
    // between the two uniform solutions, and not the weak rock's K for the whole cut
    let weak_all = layered(1, |_| 400, |_| vec![rock(f64::NEG_INFINITY, ka1)], 100, t)[1];
    let strong_all = layered(1, |_| 400, |_| vec![rock(f64::NEG_INFINITY, ka2)], 100, t)[1];
    assert!(weak_all < 1.0 && strong_all > 300.0, "the uniform cuts: {weak_all} and {strong_all}");
    assert!(coarse > weak_all + 100.0 && coarse < strong_all, "the layered cut {coarse} is between {weak_all} and {strong_all}");
    // the cut that ends inside the weak rock has the weak rock's K and the cut that ends inside the strong has the time left
    let short = layered(1, |_| 400, rocks, 100, 2.0e4)[1];
    let want = 400.0 * (-ka1 * 2.0e4f64).exp();
    assert!(short > 300.0 && (short - want).abs() < 0.05 * want, "a cut that stays in the weak rock: {short} against {want}");
}

#[test]
fn a_bed_cut_through_a_weak_rock_never_goes_under_what_the_strong_rock_below_it_allows() {
    // 30 cells of a river rising 20 m a km from a mouth 300 m over the sea, the rock under the top 60 m of every cell ten to a thousand times stronger than that top: for every cell
    // that leaves its top rock the bed after is no lower than the downstream bed plus the height of the rock's floor over it, taken down by the strong rock's K for every step there
    // is (y' = y / (1 + dt ka) at the least: the strong K allows no more), and that is not what the weak K allows
    let (cells, steps, years) = (30usize, 100usize, 2.0e7);
    let weak = 3.0e-6;
    let height = |i: usize| (300 + 20 * (i - 1)) as i16;
    let rocks = |i: usize| vec![rock(f64::from(height(i)) - 60.0, weak * (1.0 + (i % 5) as f64)), rock(f64::NEG_INFINITY, weak / (10.0 * (1.0 + (i % 4) as f64 * 30.0)))];
    let z = layered(cells, height, rocks, steps, years);
    let dt = years / steps as f64;
    let bound = |i: usize, zd: f64| {
        let r = rocks(i);
        zd + (r[0].floor_m - zd) / pow(1.0 + dt * r[1].ka, steps as f64)
    };
    let mut crossed = 0;
    for i in 1..=cells {
        if z[i] < rocks(i)[0].floor_m {
            crossed += 1;
            let zd = if i == 1 { 0.0 } else { z[i - 1] };
            assert!(z[i] >= bound(i, zd) - 1.0e-9, "cell {i}: the bed {} is under the strong rock's bound {}", z[i], bound(i, zd));
        }
    }
    assert!(crossed >= 10, "{crossed} cells leave their top rock");
    // the weak rock's K for the whole cut (the law before this one) puts the bed of some cells far under their bound
    let old = layered(cells, height, |i| vec![rock(f64::NEG_INFINITY, rocks(i)[0].ka)], steps, years);
    let under = (1..=cells).filter(|&i| old[i] < bound(i, if i == 1 { 0.0 } else { old[i - 1] }) - 1.0e-9).count();
    assert!(under >= 5, "the weak rock's K for the whole cut goes under the bound in {under} cells");
}

// ---------------------------------------------------------------------------
// The rock rises (`incise_layered`'s `uplift`)
// ---------------------------------------------------------------------------

/// `incise_layered` as it was before the rock's rise (the loop of the commit this cure is made on, copied here as the reference of the bit-for-bit test: no `uplift`, the floors where
/// `Stratum::floor_m` puts them).
fn incise_layered_before_the_rise(net: &Net, order: &[u32], strata: &Strata, n: f64, years: f64, steps: usize, z: &mut [f64]) {
    let steps = steps.max(1);
    let dt = years / steps as f64;
    let mut at: Vec<u32> = strata.span.iter().map(|s| s.0).collect();
    for _ in 0..steps {
        for &iu in order {
            let i = iu as usize;
            let (first, end) = strata.span[i];
            if first == end {
                continue;
            }
            let d = net.down[i] as usize;
            let zd = if net.land(d) { z[d] } else { 0.0 };
            let mut y = z[i] - zd;
            if !(y > 0.0) {
                continue;
            }
            let mut zc = z[i];
            let mut left = dt;
            let mut j = at[i] as usize;
            let last = end as usize - 1;
            loop {
                while j < last && zc <= strata.rock[j].floor_m {
                    j += 1;
                }
                let r = &strata.rock[j];
                if j == last || r.floor_m <= zd {
                    y = implicit_height(y, left * r.ka, n);
                    break;
                }
                let y_floor = r.floor_m - zd;
                let spent = (y - y_floor) / (r.ka * pow(y_floor, n));
                if !(spent < left) {
                    y = implicit_height(y, left * r.ka, n);
                    break;
                }
                left -= spent;
                y = y_floor;
                zc = r.floor_m;
                j += 1;
            }
            z[i] = zd + y;
            at[i] = j as u32;
        }
    }
}

/// A tree of 50 land cells over a sea at cell 0 on a map one row high: a trunk of 20 cells (cell x drains to x - 1, cell 1 to the sea), a branch of 15 cells (21 to 35) that joins the
/// trunk at cell 10 and a branch of 15 (36 to 50) that joins at cell 15. Heights rise 20 m a km upstream from a mouth 300 m over the sea; the areas are the cells that drain through.
fn tree() -> (Vec<i16>, Vec<u32>, Vec<u32>) {
    let n = 51usize;
    let mut down = vec![NO_CELL; n];
    for x in 1..=20usize {
        down[x] = x as u32 - 1;
    }
    for x in 21..=35usize {
        down[x] = if x == 21 { 10 } else { x as u32 - 1 };
    }
    for x in 36..=50usize {
        down[x] = if x == 36 { 15 } else { x as u32 - 1 };
    }
    // the number of cells to the sea
    let hops = |mut x: usize| {
        let mut k = 0;
        while x != 0 {
            x = down[x] as usize;
            k += 1;
        }
        k
    };
    let height: Vec<i16> = (0..n).map(|x| if x == 0 { 0 } else { (300 + 20 * (hops(x) - 1)) as i16 }).collect();
    let mut area = vec![0u32; n];
    for x in (1..n).rev() {
        area[x] += 1;
        let d = down[x] as usize;
        if d != 0 {
            area[d] += area[x];
        }
    }
    (height, down, area)
}

/// Three rocks to a cell of the tree, a different constant in each (a weak top rock, a middle, a strong base) with floors that the cut of 2e7 yr crosses.
fn tree_rocks(h: &[i16]) -> Strata {
    let mut st = Strata::new(h.len());
    for i in 1..h.len() {
        let top = f64::from(h[i]);
        st.set(i, &[rock(top - 40.0 - 5.0 * (i % 7) as f64, 4.0e-6 * (1.0 + (i % 5) as f64)), rock(top - 150.0, 6.0e-7 * (1.0 + (i % 3) as f64)), rock(f64::NEG_INFINITY, 5.0e-8)]);
    }
    st
}

#[test]
fn with_no_rise_the_layered_solver_is_the_solver_before_the_rise_to_the_bit() {
    let (h, d, a) = tree();
    let skip = vec![false; h.len()];
    let net = net(h.len(), &h, &d, &a, &skip);
    let ord = net.downstream_order();
    let st = tree_rocks(&h);
    let z0: Vec<f64> = h.iter().map(|&x| f64::from(x)).collect();
    let bits = |z: &[f64]| z.iter().map(|x| x.to_bits()).collect::<Vec<u64>>();
    let mut crossed = 0usize;
    for &n in &[1.0, 1.7] {
        let mut z_ref = z0.clone();
        incise_layered_before_the_rise(&net, &ord, &st, n, 2.0e7, 100, &mut z_ref);
        // the cut crosses floors (so the reference is the layered cut and not one rock's): count the cells whose bed ends under their top rock's floor
        crossed += (1..h.len()).filter(|&i| z_ref[i] < st.of(i)[0].floor_m).count();
        // no field, an all-zero field, and a field that is zero over the whole of the cells it is read at (a longer one)
        for (what, field) in [("no field", Vec::<f64>::new()), ("an all-zero field", vec![0.0; h.len()]), ("a longer field of zeros", vec![0.0; 3 * h.len()])] {
            let mut z = z0.clone();
            incise_layered(&net, &ord, &st, &field, n, 2.0e7, 100, &mut z);
            assert_eq!(bits(&z), bits(&z_ref), "n {n}, {what}: the bed is not the one of the solver before the rise, to the last bit");
        }
        // a rise on the cells of one branch only (the cells 21 to 35 and what drains to them): the cells that do not drain through them are cut as before, to the last bit, the branch is not
        let mut field = vec![0.0; h.len()];
        for x in 21..=35 {
            field[x] = 1.0e-4;
        }
        let mut z = z0.clone();
        incise_layered(&net, &ord, &st, &field, n, 2.0e7, 100, &mut z);
        for i in (1..=20).chain(36..=50) {
            assert_eq!(z[i].to_bits(), z_ref[i].to_bits(), "n {n}: cell {i} drains nowhere near the branch that rises and is cut differently");
        }
        assert!((21..=35).all(|i| z[i] > z_ref[i]), "n {n}: the branch whose rock rises stands higher");
    }
    assert!(crossed > 60, "the cut leaves the top rock in only {crossed} cells over the two exponents: the test would test little");
}

#[test]
#[ignore = "COST: the layered solver before the rise, with no rise (an empty field, and a field of zeros) and with a rise, on a river of 30,000 cells x 100 steps (PRINTS ONLY)"]
fn the_rise_costs_the_solver_what_one_more_add_a_cell_a_step_costs() {
    let n_cells = 30_000usize;
    let (h, d, a) = row(n_cells, 0.5, 300.0);
    let skip = vec![false; h.len()];
    let net = net(h.len(), &h, &d, &a, &skip);
    let ord = net.downstream_order();
    let mut st = Strata::new(h.len());
    for i in 1..h.len() {
        let top = f64::from(h[i]);
        st.set(i, &[rock(top - 40.0, 3.0e-6 * (1.0 + (i % 5) as f64)), rock(top - 150.0, 6.0e-7), rock(f64::NEG_INFINITY, 5.0e-8)]);
    }
    let z0: Vec<f64> = h.iter().map(|&x| f64::from(x)).collect();
    let (empty, zeros, rising) = (Vec::<f64>::new(), vec![0.0f64; h.len()], vec![5.0e-5f64; h.len()]);
    let best = |f: &dyn Fn(&mut Vec<f64>)| {
        let mut best = f64::INFINITY;
        for _ in 0..9 {
            let mut z = z0.clone();
            let t = std::time::Instant::now();
            f(&mut z);
            best = best.min(t.elapsed().as_secs_f64());
            std::hint::black_box(&z);
        }
        best
    };
    let before = best(&|z| incise_layered_before_the_rise(&net, &ord, &st, 1.0, 2.0e7, 100, z));
    let no_field = best(&|z| incise_layered(&net, &ord, &st, &empty, 1.0, 2.0e7, 100, z));
    let zero_field = best(&|z| incise_layered(&net, &ord, &st, &zeros, 1.0, 2.0e7, 100, z));
    let rise = best(&|z| incise_layered(&net, &ord, &st, &rising, 1.0, 2.0e7, 100, z));
    println!("[river:cost] 30,000 cells x 100 steps, best of 9: before the rise {:.1} ms; no field {:.1} ms ({:+.1} %); a field of zeros {:.1} ms ({:+.1} %); a rise {:.1} ms ({:+.1} %)", before * 1e3, no_field * 1e3, 100.0 * (no_field / before - 1.0), zero_field * 1e3, 100.0 * (zero_field / before - 1.0), rise * 1e3, 100.0 * (rise / before - 1.0));
}

/// A river of `n_cells` cells over a sea at cell 0, one rock of constant `k` (K, m^0.2/yr) in every cell, the catchment of cell x `n_cells - x + 1` km2 (a head of 1 km2, a mouth of
/// `n_cells`); the rocks, the constants of the law and the net's arrays are returned for the solver.
fn one_river(n_cells: usize, k: &[f64]) -> (Vec<i16>, Vec<u32>, Vec<u32>, Vec<f64>) {
    let (h, d, a) = row(n_cells, 0.0, 1.0);
    let net0 = Net { w: h.len(), h: 1, height: &h, down: &d, area_km2: &a, skip: &vec![false; h.len()] };
    let ka: Vec<f64> = (0..h.len()).map(|i| if i == 0 { 0.0 } else { coefficient(&net0, i, k[i] as f32, 0.4, 1.0, 1) }).collect();
    (h, d, a, ka)
}

#[test]
fn a_bed_under_a_steady_rise_comes_to_the_slope_where_it_cuts_as_fast_as_its_rock_rises_and_with_no_rise_decays_to_the_sea() {
    let n_cells = 60usize;
    // (`coefficient` takes K as the f32 the realm's tables are cast to: the K the law is solved with, and so the K of the expected slope, is that f32)
    let (k_rock, u) = (f64::from(1.0e-5f32), 1.0e-4f64);
    let (h, d, a, ka) = one_river(n_cells, &vec![k_rock; n_cells + 1]);
    let skip = vec![false; h.len()];
    let net = net(h.len(), &h, &d, &a, &skip);
    let ord = net.downstream_order();
    let mut st = Strata::new(h.len());
    for i in 1..h.len() {
        st.set(i, &[rock(f64::NEG_INFINITY, ka[i])]);
    }
    // the law: dz/dt = U - K A^m S^n with n = 1 comes to S = U / (K A^m) in every cell, which does not read the solver's own constant: the area in m2 and the table's K
    let steady_slope = |i: usize| u / (k_rock * pow(f64::from(a[i]) * 1.0e6, 0.4));
    let ka_min = (1..h.len()).map(|i| ka[i]).fold(f64::INFINITY, f64::min);
    // (a) from the sea's own level: 20 Myr in steps of 10 kyr. The scheme's steady state is the continuous one exactly (z1 = z0 + U dt - dt ka y1 is at rest where ka y = U, whatever dt), so what is
    // left of the slope's error after N steps is the transient of the slowest cell: (1 + dt ka_min)^-N, which the test requires to be under 1e-12 before it asks the slopes for 1e-9 (relative; the rounding of a bed 1,000 m high is 1e-13 m)
    let (years, steps) = (2.0e7, 2000usize);
    let dt = years / steps as f64;
    let transient = pow(1.0 + dt * ka_min, -(steps as f64));
    assert!(transient < 1.0e-12, "the run is too short for its own tolerance: the slowest cell's transient is {transient}");
    let uplift = vec![u; h.len()];
    let mut z = vec![0.0f64; h.len()];
    incise_layered(&net, &ord, &st, &uplift, 1.0, years, steps, &mut z);
    let mut worst = 0.0f64;
    for i in 1..h.len() {
        let zd = if i == 1 { 0.0 } else { z[i - 1] };
        let s = (z[i] - zd) / 1000.0;
        let want = steady_slope(i);
        worst = worst.max((s / want - 1.0).abs());
        assert!((s / want - 1.0).abs() < 1.0e-9, "cell {i}: slope {s} against U / (K A^m) = {want}");
    }
    println!("[river:rise] a river of {n_cells} cells under U = {} m/Myr for {} Myr in {steps} steps: the slope is U / (K A^m) to {worst:.2e} (relative; the transient left {transient:.1e}); head {:.4}, mouth {:.4}", u * 1.0e6, years * 1.0e-6, steady_slope(n_cells), steady_slope(1));
    // and it stays there: another epoch from the steady bed does not move it
    let z_steady = z.clone();
    incise_layered(&net, &ord, &st, &uplift, 1.0, years, steps, &mut z);
    assert!((1..h.len()).all(|i| (z[i] - z_steady[i]).abs() < 1.0e-6), "the steady bed moved in a second epoch under the same rise");
    // (b) the transient of the mouth cell, whose bed has the sea (0) under it: z(t) = (U / ka) (1 - exp(-ka t)); the implicit step is (U / ka) (1 - (1 + x)^-N) with x = dt ka, so the two differ by at
    // most (x / 2) (N x) exp(-N x) (U / ka) <= (x / 2) (U / ka) over the whole run: the tolerance is that bound, from the step size
    let (t_short, steps_short) = (1.0 / ka[1], 100usize);
    let x = (t_short / steps_short as f64) * ka[1];
    let mut zm = vec![0.0f64; h.len()];
    incise_layered(&net, &ord, &st, &uplift, 1.0, t_short, steps_short, &mut zm);
    let exact = (u / ka[1]) * (1.0 - (-ka[1] * t_short).exp());
    println!("[river:rise] the mouth cell after one time constant: {} m, the law's {exact} m (the step's bound {:.3} m)", zm[1], 0.5 * x * u / ka[1]);
    assert!((zm[1] - exact).abs() <= 0.5 * x * (u / ka[1]), "the mouth cell's bed {} against the law's {exact}", zm[1]);
    // (c) with no rise, the same river from the steady bed decays to the sea: the bed never rises and ends under a thousandth of a metre
    let mut zd = z_steady.clone();
    let top0 = zd[n_cells];
    assert!(top0 > 500.0, "the steady bed's head stands {top0} m over the sea");
    let mut prev = zd.clone();
    for _ in 0..40 {
        incise_layered(&net, &ord, &st, &[], 1.0, 5.0e6, 500, &mut zd);
        assert!((1..h.len()).all(|i| zd[i] <= prev[i] + 1.0e-9), "a bed with no rise under it rose");
        prev = zd.clone();
    }
    let worst_left = (1..h.len()).map(|i| zd[i]).fold(0.0, f64::max);
    println!("[river:rise] the same river with no rise, 200 Myr: the head stood {top0:.0} m, the highest bed left is {worst_left:.2e} m");
    assert!(worst_left < 1.0e-3, "the river with no rise has not come down to the sea: {worst_left} m left");
}

#[test]
fn the_floors_rise_with_the_rock_so_a_bed_held_up_by_the_rise_passes_from_a_weak_rock_into_the_strong_one_below_it() {
    // a river of 60 cells in a weak rock (K 1e-5) over a strong one (K 1e-6) under U = 50 m/Myr, started on the weak rock's steady bed (it holds it as long as it is in the weak rock). The weak rock's
    // floor stands `thick` m under that bed at the start in every cell. The rock rises at U and the bed holds its height, so the floor reaches the bed after thick / U = 1.946 Myr = 194.6 steps of 10 kyr:
    // the bed is wholly in the weak rock for 194 steps; in the 195th (index 194, from 194 to 195 steps) the floor, taken at its height at the step's end, stands 0.2 m over the bed's steady height, so
    // the step is split at the floor, and from the 196th the cell is cut with the strong rock's constant
    let (n_cells, u, thick) = (60usize, 5.0e-5f64, 97.3f64);
    let (k_weak, k_strong) = (f64::from(1.0e-5f32), f64::from(1.0e-6f32));
    let (h, d, a, ka_w) = one_river(n_cells, &vec![k_weak; n_cells + 1]);
    let (_, _, _, ka_s) = one_river(n_cells, &vec![k_strong; n_cells + 1]);
    let skip = vec![false; h.len()];
    let net = net(h.len(), &h, &d, &a, &skip);
    let ord = net.downstream_order();
    // the weak steady bed: the sum of U / ka over the cells from the mouth
    let mut z_weak = vec![0.0f64; h.len()];
    for i in 1..h.len() {
        z_weak[i] = if i == 1 { 0.0 } else { z_weak[i - 1] } + u / ka_w[i];
    }
    let mut st = Strata::new(h.len());
    for i in 1..h.len() {
        st.set(i, &[rock(z_weak[i] - thick, ka_w[i]), rock(f64::NEG_INFINITY, ka_s[i])]);
    }
    let uplift = vec![u; h.len()];
    let dt = 1.0e4;
    let run = |steps: usize| {
        let mut z = z_weak.clone();
        incise_layered(&net, &ord, &st, &uplift, 1.0, steps as f64 * dt, steps, &mut z);
        z
    };
    // the floor has not come up to the bed: it holds the weak rock's steady bed, every cell
    let before = run(194);
    let worst_before = (1..h.len()).map(|i| (before[i] - z_weak[i]).abs()).fold(0.0, f64::max);
    assert!(worst_before < 1.0e-6, "194 steps: the bed moved {worst_before} m while it was in the weak rock");
    // the mouth cell (the sea, 0, under it) through the step the floor reaches it and the one after, by the scheme's own pieces: y0 = the steady height and the lift; the floor at the step's end stands
    // `floor_end` over the sea; the step spends (y0 - y_floor) / (ka_weak y_floor) in the weak rock, the rest of it in the strong one; the next step is the strong rock's
    let (kw, ks, y_w) = (ka_w[1], ka_s[1], u / ka_w[1]);
    let floor_end = (y_w - thick) + u * 195.0 * dt;
    let y0 = y_w + u * dt;
    let spent = (y0 - floor_end) / (kw * floor_end);
    assert!(spent > 0.0 && spent < dt, "the step is split by the floor: {spent} of {dt} yr in the weak rock");
    let y_195 = floor_end / (1.0 + (dt - spent) * ks);
    let y_196 = (y_195 + u * dt) / (1.0 + dt * ks);
    let (after_195, after) = (run(195), run(196));
    assert!((after_195[1] - y_195).abs() < 1.0e-9 * y_195, "the step the floor reaches the bed in: the mouth's bed {} against the split step's {y_195}", after_195[1]);
    assert!((after[1] - y_196).abs() < 1.0e-9 * y_196, "the step after it: the mouth's bed {} against the strong rock's step {y_196}", after[1]);
    assert!((1..h.len()).all(|i| after[i] > z_weak[i] + 1.0e-3), "every cell leaves the weak steady bed upward once the floor has reached it");
    // long after: the slopes are the strong rock's, U / (K_strong A^m), not the weak rock's (ten times lower); 2e8 yr of 20,000 steps (the strong rock's head has a time constant of 4 Myr)
    let ka_min = (1..h.len()).map(|i| ka_s[i]).fold(f64::INFINITY, f64::min);
    let steps = 20_000usize;
    let transient = pow(1.0 + dt * ka_min, -((steps - 196) as f64));
    assert!(transient < 1.0e-12, "the run is too short for its own tolerance: {transient}");
    let z = run(steps);
    let mut worst = 0.0f64;
    for i in 1..h.len() {
        let zd = if i == 1 { 0.0 } else { z[i - 1] };
        let s = (z[i] - zd) / 1000.0;
        let want = u / (k_strong * pow(f64::from(a[i]) * 1.0e6, 0.4));
        let weak = u / (k_weak * pow(f64::from(a[i]) * 1.0e6, 0.4));
        worst = worst.max((s / want - 1.0).abs());
        assert!((s / want - 1.0).abs() < 1.0e-9, "cell {i}: slope {s}, the strong rock's {want} (the weak rock's {weak})");
    }
    println!("[river:rise] weak over strong under U = {} m/Myr: held the weak steady bed for 194 steps, left it in the 195th through the floor (split step) and the 196th by the strong rock's; after {} Myr the slope is U / (K_strong A^m) to {worst:.1e} (relative)", u * 1.0e6, steps as f64 * dt * 1.0e-6);
    // with a rock that has no floor to rise to (one rock, the weak one's constant) the bed would stay the weak steady one: the strong slope is the floors' doing
    let mut one = Strata::new(h.len());
    for i in 1..h.len() {
        one.set(i, &[rock(f64::NEG_INFINITY, ka_w[i])]);
    }
    let mut zo = z_weak.clone();
    incise_layered(&net, &ord, &one, &uplift, 1.0, steps as f64 * dt, steps, &mut zo);
    assert!((1..h.len()).all(|i| (zo[i] - z_weak[i]).abs() < 1.0e-6), "the weak rock alone should hold its steady bed");
    assert!(z[n_cells] > 5.0 * zo[n_cells], "the strong rock's bed ({}) stands over the weak rock's ({})", z[n_cells], zo[n_cells]);
}

#[test]
fn a_bed_its_river_cannot_hold_comes_down_with_its_ground_and_a_bed_that_holds_its_profile_is_not_touched() {
    // UNDER ITS GROUND (11-29, `incise_under_ground`). One river of 40 cells under a rise U, its ground falling `fall_per_rise` for each metre its rock rises (rebound 2750 / 3300:
    // the ground falls 0.2 m for each metre of rise).
    let n_cells = 40usize;
    let u = 2.5e-4f64;
    let fall_per_rise = (1.0 - 2750.0 / 3300.0) / (2750.0 / 3300.0);
    let (years, steps) = (2.0e7, 100usize);
    let run = |k_rock: f64, under: bool, canyon_m: f64| -> (Vec<f64>, Vec<f64>) {
        let (h, d, a, ka) = one_river(n_cells, &vec![k_rock; n_cells + 1]);
        let skip = vec![false; h.len()];
        let net = net(h.len(), &h, &d, &a, &skip);
        let ord = net.downstream_order();
        let mut st = Strata::new(h.len());
        for i in 1..h.len() {
            st.set(i, &[rock(f64::NEG_INFINITY, ka[i])]);
        }
        // every bed starts `canyon_m` under its ground
        let level: Vec<f64> = h.iter().map(|&v| f64::from(v) + canyon_m).collect();
        let uplift = vec![u; h.len()];
        let mut z: Vec<f64> = h.iter().map(|&v| f64::from(v)).collect();
        z[0] = 0.0;
        if under {
            incise_under_ground(&net, &ord, &st, &uplift, &level, fall_per_rise, 1.0, years, steps, &mut z);
        } else {
            incise_layered(&net, &ord, &st, &uplift, 1.0, years, steps, &mut z);
        }
        (z, level)
    };
    // (a) a rock the river cannot cut (K a millionth of a strong rock's): with no ground held over it the bed is carried up by its rock, 5,000 m in the epoch; under its ground it
    // ends ON the ground, which has fallen 0.2 x 5,000 = 1,000 m (or at the sea, where the ground has gone under it), every cell
    let (z_free, level) = run(1.0e-13, false, 0.0);
    let (z_held, _) = run(1.0e-13, true, 0.0);
    let rise = u * years;
    for i in 1..level.len() {
        assert!(z_free[i] > level[i] + 0.99 * rise, "cell {i}: a bed nothing holds down is carried up with its rock: {} from {}", z_free[i], level[i]);
        let ground_end = level[i] - fall_per_rise * rise;
        let below = if i == 1 { 0.0 } else { z_held[i - 1] };
        let want = ground_end.max(below);
        assert!((z_held[i] - want).abs() < 1.0e-6, "cell {i}: the bed {} is not on its ground {ground_end} (the bed it drains to {below})", z_held[i]);
    }
    // (b) a river in a weak rock at the bottom of a canyon 6 km deep: it holds its bed near its graded profile while the ground comes down 1,000 m, the ground is never met, and
    // the bed is the one `incise_layered` leaves to the last bit
    let (z_free, level) = run(1.0e-3, false, 6000.0);
    let (z_held, _) = run(1.0e-3, true, 6000.0);
    for i in 1..level.len() {
        assert!(z_free[i] < level[i] - fall_per_rise * rise, "cell {i}: this river was to end under its ground: {} against {}", z_free[i], level[i] - fall_per_rise * rise);
        assert_eq!(z_held[i].to_bits(), z_free[i].to_bits(), "cell {i}: a bed under its ground all the way was moved by the ground");
    }
    // (c) with no rise the ground does not fall and a valid start bed is under it: the two solvers are one, to the last bit, on the tree of several rocks
    let (h, d, a) = tree();
    let skip = vec![false; h.len()];
    let net = net(h.len(), &h, &d, &a, &skip);
    let ord = net.downstream_order();
    let st = tree_rocks(&h);
    let level: Vec<f64> = h.iter().map(|&v| f64::from(v)).collect();
    let (mut z1, mut z2) = (level.clone(), level.clone());
    incise_layered(&net, &ord, &st, &[], 1.0, 2.0e7, 100, &mut z1);
    incise_under_ground(&net, &ord, &st, &[], &level, fall_per_rise, 1.0, 2.0e7, 100, &mut z2);
    assert!(z1.iter().zip(&z2).all(|(p, q)| p.to_bits() == q.to_bits()), "with no rise the ground changed the cut");
}

#[test]
fn a_bed_the_bed_below_it_has_risen_above_stands_at_the_lip_and_is_not_cut() {
    // two cells: the mouth's rock rises at 2U and is too strong to cut in 100 steps; the cell above it rises at U and starts at the same height: after a step the bed it drains to has risen over it
    let (h, d, a) = row(2, 0.0, 5.0);
    let skip = vec![false; h.len()];
    let net = net(h.len(), &h, &d, &a, &skip);
    let ord = net.downstream_order();
    let mut st = Strata::new(h.len());
    st.set(1, &[rock(f64::NEG_INFINITY, 1.0e-30)]);
    st.set(2, &[rock(f64::NEG_INFINITY, 1.0e-3)]);
    let u = 1.0e-4;
    let mut z: Vec<f64> = vec![0.0, 5.0, 5.0];
    incise_layered(&net, &ord, &st, &[0.0, 2.0 * u, u], 1.0, 1.0e4, 100, &mut z);
    assert!((z[1] - (5.0 + 2.0 * u * 1.0e4)).abs() < 1.0e-9, "the mouth's bed rises with its rock: {}", z[1]);
    // the mouth cell is not cut (ka = 1e-30) and rises 2U, the cell above it rises U from the same height: the bed it drains to is over it from the first step on, it is not cut (its
    // constant is large: a cut would have it fall to the bed below it) and stands at the bed it drains to, the lip of its hollow, which is what the realm keeps (`Realm::river_bed` never rises downstream)
    assert_eq!(z[2], z[1], "the hollow stands at its lip: {} against {}", z[2], z[1]);
    // the same two cells with no rise under either and the upper one a metre over the lower: it is cut as ever, down toward the lower (which keeps its 5 m at ka = 1e-30), and not under it
    let mut z0 = vec![0.0, 5.0, 6.0];
    incise_layered(&net, &ord, &st, &[], 1.0, 1.0e4, 100, &mut z0);
    assert!(z0[1] == 5.0 && z0[2] >= z0[1] && z0[2] < 5.01, "no rise: the upper cell is cut down to the lower: {} {}", z0[1], z0[2]);
}

// ---------------------------------------------------------------------------
// The realm's rivers (`river_realm.rs`): the epochs played with the flag on
// ---------------------------------------------------------------------------

mod realm_runs {
    use super::super::super::realm::{Realm, Settings, World};
    use crate::world::geology::EPOCHS;
    use std::sync::{Arc, OnceLock};

    fn world(seed: u32) -> Arc<World> {
        static W: OnceLock<std::sync::Mutex<Vec<(u32, Arc<World>)>>> = OnceLock::new();
        let m = W.get_or_init(|| std::sync::Mutex::new(Vec::new()));
        let mut g = m.lock().unwrap_or_else(|e| e.into_inner());
        if let Some((_, w)) = g.iter().find(|(s, _)| *s == seed) {
            return w.clone();
        }
        let w = Arc::new(World::of_seed(seed, &Settings::default()));
        g.push((seed, w.clone()));
        w
    }

    /// Seed `seed` at `n`, played with the rivers on or off (`feedback`: the beds' depth in the relief window).
    pub fn play(seed: u32, n: i32, on: bool, feedback: bool) -> Realm {
        let mut set = Settings { grid_n: n, ..Settings::default() };
        set.river.on = on;
        set.river.relief_feedback = feedback;
        let mut r = Realm::new(world(seed), &set).expect("the realm");
        r.run().expect("the epochs");
        assert_eq!(r.rows.len(), EPOCHS);
        r
    }

    fn print_rows(tag: &str, r: &Realm) {
        for row in &r.rows {
            let x = &row.river;
            let top: Vec<String> = x.top.iter().take(3).map(|c| format!("{:.0} m (cut {:.0}) {:.0} km at ({},{}) A {}", c.depth_m, c.carved_m, c.length_km, c.x_km, c.y_km, c.area_km2)).collect();
            println!(
                "[river:{tag}] e{:2} {:5} chan {:5} cut {:5} faster {:5} E_riv {:8.1} (max {:9.1}) E_col {:7.1} m/Myr | extra {:.3e} km3 (mean {:.4} m) | depth mean {:6.1} max {:7.1} | canyons {:3} {:7.1} km | theta {:.2} ksn {:.0} hack {:.2}A^{:.2} | rivers {:3} open {:3} step {:5.0} front {:5.1} km resp {:8.3} Myr | strip {:7.1} m denud {:7.1} m/Myr co2 {:.4e} | {top:?}",
                row.t,
                row.sky,
                x.channel_cells,
                x.cut_cells,
                x.faster_cells,
                x.e_riv_mean_m_myr,
                x.e_riv_max_m_myr,
                x.e_col_mean_m_myr,
                x.extra_km3,
                x.extra_m_mean,
                x.depth_mean_m,
                x.depth_max_m,
                x.canyons,
                x.canyon_km,
                x.theta,
                x.ksn_median,
                x.hack_c,
                x.hack_h,
                x.rivers,
                x.knick_open,
                x.knick_step_m_max,
                x.knick_front_km_max,
                x.response_myr_median,
                x.strip_m_mean,
                row.denudation_mean_m_myr,
                row.co2_consumed_mol as f64,
            );
        }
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

    fn checked(r: &Realm) {
        for row in &r.rows {
            assert!(row.book_ok, "the book broke at epoch {}", row.t);
            assert!(row.th_book_ok, "the planet's carbon changed at epoch {}", row.t);
        }
        assert!(r.book().is_ok());
    }

    #[test]
    fn n32_the_rivers_keep_the_book_and_their_slots_are_a_small_part_of_the_strip() {
        let on = play(22, 32, true, true);
        checked(&on);
        let mut rivers_ran = 0;
        for row in &on.rows {
            let x = &row.river;
            assert!(x.on);
            rivers_ran += u32::from(x.channel_cells > 0);
            assert!(x.extra_km3 >= 0.0 && x.unowned_km3 >= 0.0 && x.depth_max_m >= 0.0);
            assert!(x.depth_max_m < 30000.0, "a bed {} m under the ground", x.depth_max_m);
            // the slot is rock the stack gives through the same cut as the relief law's (the book above is exact with it): a small part of it
            assert!(x.extra_m_mean <= 0.05 * x.strip_m_mean.max(1.0), "epoch {}: the slots took {} m a column of a strip of {} m", row.t, x.extra_m_mean, x.strip_m_mean);
            for c in &x.top {
                assert!(c.carved_m >= 100.0 && c.depth_m >= c.carved_m - 1.0 && c.length_km >= 1.0 && c.area_km2 >= 25);
            }
        }
        assert!(rivers_ran >= 20, "rivers ran in {rivers_ran} epochs");
        let off = play(22, 32, false, true);
        checked(&off);
        assert!(off.rows.iter().all(|r| !r.river.on && r.river.channel_cells == 0), "the flag off runs no river");
        assert!(off.river_extra.iter().all(|&x| x == 0.0) && off.river_d.iter().all(|&d| d == 0.0));
        // epoch 0: the bed starts at the ground, the first epoch's strip is the relief law's plus the slots (epoch 0 has no depth to read), so
        // the two realms' first epochs differ by the slots alone
        let (a, b) = (&on.rows[0], &off.rows[0]);
        let rel = (a.co2_consumed_mol as f64 / (b.co2_consumed_mol as f64).max(1.0) - 1.0).abs();
        println!("[river:n32] epoch 0 CO2 consumed on / off: {} / {} ({:.3} %)", a.co2_consumed_mol, b.co2_consumed_mol, 100.0 * rel);
        assert!(rel < 0.02);
    }

    #[test]
    fn n32_two_plays_of_the_rivers_are_the_same() {
        let a = play(22, 32, true, true);
        let b = play(22, 32, true, true);
        for t in 0..EPOCHS {
            let (mut x, mut y) = (a.rows[t].river.clone(), b.rows[t].river.clone());
            x.secs = 0.0;
            y.secs = 0.0;
            assert_eq!(format!("{x:?}"), format!("{y:?}"), "epoch {t}'s rivers differ between two plays");
            assert_eq!(a.rows[t].co2_consumed_mol, b.rows[t].co2_consumed_mol);
        }
    }

    #[test]
    #[ignore = "N=8 seed 22, the rivers off and on (two full runs): writes target/planet-cache/river-n8.txt and target/planet-cache/realm-22-river.json"]
    fn n8_seed_22_the_rivers_off_and_on() {
        let n: i32 = std::env::var("N").ok().and_then(|v| v.parse().ok()).unwrap_or(8);
        let mut s = String::new();
        let mut line = |t: String| {
            println!("{t}");
            s.push_str(&t);
            s.push('\n');
        };
        let cpu0 = cpu_secs();
        let t0 = std::time::Instant::now();
        let off = if std::env::var("SKIP_OFF").is_ok() { None } else { Some(play(22, n, false, true)) };
        let cpu_off = cpu_secs() - cpu0;
        let wall_off = t0.elapsed().as_secs_f64();
        let on = play(22, n, true, true);
        let cpu_on = cpu_secs() - cpu0 - cpu_off;
        let wall_on = t0.elapsed().as_secs_f64() - wall_off;
        checked(&on);
        line(format!("[river:n8] seed 22 N={n}: off {wall_off:.0} s wall {cpu_off:.0} CPU-s; on {wall_on:.0} s wall {cpu_on:.0} CPU-s (budget 6760 x 1.35 = {:.0}); rivers' own seconds {:.1}", 6760.0 * 1.35, on.rows.iter().map(|r| r.river.secs).sum::<f64>()));
        let (mut sum_on, mut sum_off, mut ex_on, mut ex_off) = (0.0, 0.0, 0.0, 0.0);
        for t in 0..EPOCHS {
            let x = &on.rows[t].river;
            let top: Vec<String> = x.top.iter().take(5).map(|c| format!("{:.0} m deep ({:.0} m cut by the river), {:.0} km long, deepest at ({},{}) km, catchment {} km2, mouth ({},{})", c.depth_m, c.carved_m, c.length_km, c.x_km, c.y_km, c.area_km2, c.mouth_x_km, c.mouth_y_km)).collect();
            line(format!(
                "[river:n8] e{t:2} {:5} chan {:5} cut {:5} faster {:5} | E_riv mean {:6.1} max {:7.1} m/Myr vs E_col {:6.1} (by class cryst {:.1} lava {:.1} volcl {:.1} carb {:.1} clast {:.1} salt {:.1}; cells {:?}) | slots {:.3e} km3 sample (mean {:.5} m of strip {:.1} m) unowned {:.2e} | depth mean {:.1} max {:.0} m | canyons {} ({:.0} km) | theta {:.2} ksn {:.0} hack {:.2} A^{:.2} (r2 {:.2}) | rivers {} open {} step max {:.0} m front max {:.0} km response {:.0} Myr | {} s",
                on.rows[t].sky,
                x.channel_cells,
                x.cut_cells,
                x.faster_cells,
                x.e_riv_mean_m_myr,
                x.e_riv_max_m_myr,
                x.e_col_mean_m_myr,
                x.e_riv_by_lith_m_myr[0],
                x.e_riv_by_lith_m_myr[1],
                x.e_riv_by_lith_m_myr[2],
                x.e_riv_by_lith_m_myr[3],
                x.e_riv_by_lith_m_myr[4],
                x.e_riv_by_lith_m_myr[5],
                x.cells_by_lith,
                x.extra_km3,
                x.extra_m_mean,
                x.strip_m_mean,
                x.unowned_km3,
                x.depth_mean_m,
                x.depth_max_m,
                x.canyons,
                x.canyon_km,
                x.theta,
                x.ksn_median,
                x.hack_c,
                x.hack_h,
                x.hack_r2,
                x.rivers,
                x.knick_open,
                x.knick_step_m_max,
                x.knick_front_km_max,
                x.response_myr_median,
                x.secs.round()
            ));
            for (k, c) in top.iter().enumerate() {
                line(format!("[river:n8]      canyon {} of e{t}: {c}", k + 1));
            }
            if let Some(off) = &off {
                let (a, b) = (&on.rows[t], &off.rows[t]);
                sum_on += a.exhumed_m;
                sum_off += b.exhumed_m;
                ex_on += a.co2_consumed_mol as f64;
                ex_off += b.co2_consumed_mol as f64;
                line(format!(
                    "[river:n8]      e{t:2} on/off: CO2 consumed {:.4e} / {:.4e} ({:+.2} %) | denudation {:.2} / {:.2} m/Myr | exhumed {:.0} / {:.0} m | relief mean {:.0} / {:.0} m | land cols {} / {} | stripped {:.0} / {:.0} m | debris at the mouths {:.0} / {:.0} m | T end {:.3} / {:.3} K | pCO2 {:.2} / {:.2} ppm",
                    a.co2_consumed_mol as f64,
                    b.co2_consumed_mol as f64,
                    100.0 * (a.co2_consumed_mol as f64 / (b.co2_consumed_mol as f64).max(1.0) - 1.0),
                    a.denudation_mean_m_myr,
                    b.denudation_mean_m_myr,
                    a.exhumed_m,
                    b.exhumed_m,
                    a.relief_mean_m,
                    b.relief_mean_m,
                    a.land_cols,
                    b.land_cols,
                    a.stripped_m,
                    b.stripped_m,
                    a.offmap_m + a.closed_m,
                    b.offmap_m + b.closed_m,
                    a.t_k_end,
                    b.t_k_end,
                    a.p_co2_ppm_end,
                    b.p_co2_ppm_end,
                ));
            }
        }
        if off.is_some() {
            line(format!("[river:n8] TOTAL over the history: exhumed {sum_on:.0} / {sum_off:.0} m ({:+.2} %); CO2 consumed {ex_on:.4e} / {ex_off:.4e} ({:+.2} %)", 100.0 * (sum_on / sum_off - 1.0), 100.0 * (ex_on / ex_off - 1.0)));
        }
        let _ = std::fs::write("target/planet-cache/river-n8.txt", &s);
        let json = super::super::super::realm::to_json(&on);
        let _ = std::fs::write("target/planet-cache/realm-22-river.json", &json);
    }

    #[test]
    #[ignore = "scan: SEED (22), N (32), FEEDBACK (1): the epochs' river rows, on against off (PRINTS ONLY)"]
    fn river_scan() {
        let env = |k: &str, d: u64| std::env::var(k).ok().and_then(|v| v.parse::<u64>().ok()).unwrap_or(d);
        let (seed, n, fb) = (env("SEED", 22) as u32, env("N", 32) as i32, env("FEEDBACK", 1) == 1);
        let t = std::time::Instant::now();
        let on = play(seed, n, true, fb);
        println!("[river:scan] on played in {:.1} s", t.elapsed().as_secs_f64());
        print_rows("on", &on);
        if env("OFF", 1) == 1 {
            let off = play(seed, n, false, fb);
            for t in 0..EPOCHS {
                let (a, b) = (&on.rows[t], &off.rows[t]);
                println!(
                    "[river:scan] e{t:2} co2 {:.4e} / {:.4e} ({:+.2}%) | denud {:.1} / {:.1} m/Myr | exhumed {:.0} / {:.0} m | land cols {} / {} | T {:.2} / {:.2} K",
                    a.co2_consumed_mol as f64,
                    b.co2_consumed_mol as f64,
                    100.0 * (a.co2_consumed_mol as f64 / (b.co2_consumed_mol as f64).max(1.0) - 1.0),
                    a.denudation_mean_m_myr,
                    b.denudation_mean_m_myr,
                    a.exhumed_m,
                    b.exhumed_m,
                    a.land_cols,
                    b.land_cols,
                    a.t_k_end,
                    b.t_k_end,
                );
            }
        }
    }
}

// ---------------------------------------------------------------------------
// The benchmarks (printed; nothing here is asserted as a miss)
// ---------------------------------------------------------------------------

#[test]
fn a_bed_under_steady_uplift_reaches_its_steady_slope_and_the_concavity_is_m_over_n() {
    // a 120 km river whose area follows Hack's law (L = 1.27 A^0.6 km), K = 1e-6 m^0.2/yr, uplift 100 m/Myr: the bed grows until E = U
    // everywhere (S = (U/K)^(1/n) A^(-m/n): Howard et al. 1994 / Whipple & Tucker 1999), a power law of concavity m/n = 0.4 and a steepness
    // S A^m = U/K
    let n_cells = 120usize;
    let (h, d, mut a) = row(n_cells, 0.0, 1.0);
    for x in 1..=n_cells {
        let l_km = (n_cells - x + 1) as f64;
        a[x] = pow(l_km / 1.273, 1.0 / 0.6).round().max(1.0) as u32;
    }
    let skip = vec![false; h.len()];
    let net = net(h.len(), &h, &d, &a, &skip);
    let ord = net.downstream_order();
    let set = Set::default();
    let k = vec![1.0e-6f32; h.len()];
    let ka = incision_coefficients(&net, &ord, &k, set.m, set.n, 1);
    let u = 1.0e-4;
    let mut z = vec![0.0f64; h.len()];
    let dt = 1.0e4;
    let mut last = vec![0.0f64; h.len()];
    for _ in 0..8000 {
        last.clone_from(&z);
        for x in 1..h.len() {
            z[x] += u * dt;
        }
        incise(&net, &ord, &ka, 1.0, dt, 1, &mut z);
    }
    // E of the last step in the middle of the river (the lowest cells are fastest to settle; the top ones have the least area)
    let mid = 60;
    let e = (last[mid] + u * dt - z[mid]) / dt;
    assert!((e - u).abs() < 0.03 * u, "E {e} against U {u} at cell {mid}");
    let (theta, ksn) = slope_area(&net, &ord, &z, 1, set.m / set.n, 8).expect("a slope-area fit");
    println!("[river:steady] theta {theta:.3} (m/n = {:.2}); ksn {ksn:.1} m^0.6 (U/K = {:.1}); Whipple 2013: observed steady 0.4-0.7, theta_ref 0.45", set.m / set.n, u / 1.0e-6);
    assert!((theta - 0.4).abs() < 0.04, "concavity {theta}");
    assert!((ksn - 100.0).abs() < 8.0, "steepness {ksn}");
    // the same bed's normalized steepness at theta_ref 0.45 and the ksn-E relation the sources print
    let (_, ksn45) = slope_area(&net, &ord, &z, 1, 0.45, 8).expect("fit");
    println!("[river:steady] ksn(theta_ref 0.45) {ksn45:.0} m^0.9 at E = {:.0} m/Ma; the field: ksn = 16 E^0.5 (E Tibet) -> {:.0}, 5.75 E^0.5 (San Gabriel) -> {:.0}; the law's n = 1 has ksn ~ E (Lague 2014 p. 41: the field's phi is 0.25-1, mostly 0.5)", u * 1.0e6, 16.0 * pow(u * 1.0e6, 0.5), 5.75 * pow(u * 1.0e6, 0.5));
}

#[test]
fn the_law_at_the_colorados_own_numbers_is_printed_against_the_grand_canyons_dated_incision() {
    // rivers.md (bench) 5, 9: Lees Ferry's 289,561 km2, the pre-dam mean flow 470 m3/s over it (0.0513 m/yr), the canyon's mean slope 610 m over 446 km
    let set = Set::default();
    let (a_m2, s, runoff) = (2.8956e11, 610.0 / 446.0e3, 0.0513);
    let rf = pow(runoff / 0.25, 0.59);
    println!("[river:colorado] A {a_m2:.4e} m2, S {s:.3e}, runoff {runoff} m/yr (K factor {rf:.3}); dated incision: Crow 2014 east 160+/-8, central 97 (+77 -30), west 101+/-3 m/Ma; Karlstrom 2008 east 175-250, west 50-80; Pederson 133-144 (east), 72-92 (west); Cook 2009 Glen Canyon 250-830");
    let mut prev = 0.0;
    for l in LITHS {
        let e = set.k_of(l, rf) * pow(a_m2, set.m) * s * 1.0e6;
        println!("[river:colorado] {:>14}: K {:.1e} m^0.2/yr -> E = {:9.1} m/Myr ({:.2} x Crow's east 160, {:.2} x the west 101)", l.label(), set.k[l as usize], e, e / 160.0, e / 101.0);
        assert!(e.is_finite() && e > 0.0);
        let _ = prev;
        prev = e;
    }
    // K by strength: Stock et al. 2005 Fig. 14: dz/dt = 5.12 T^-1.96 (mm/yr, MPa): a mudstone of 0.25 MPa against a 10 MPa granite
    let by_strength = pow(10.0 / 0.25, 1.96);
    println!("[river:colorado] the strength law's mudstone / granite = {by_strength:.0}; the table's clastic / crystalline = {:.0}", set.k[Lith::Clastic as usize] / set.k[Lith::Crystalline as usize]);
    // the canyon: 1.5 km deep at 160 m/Ma needs 9 Ma; the canyon's top width at its sides' 30 degrees over a bed of the river's own width
    let q = discharge_m3_s(289_561.0, runoff);
    let w = set.width_m(q);
    println!("[river:colorado] Q {q:.0} m3/s (USGS 470), W = {:.0} m for the law (Attal k_w); a canyon 1524 m deep (NPS) at {} deg sides is {:.0} m across at the top (NPS: 16 km at the Village, up to 29 km)", w, set.side_deg, set.top_width_m(w, 1524.0));
}

#[test]
fn the_knickpoint_celerity_of_the_law_is_printed_against_whittaker_and_boulton_and_rosenbloom_and_anderson() {
    let set = Set::default();
    // Whittaker & Boulton 2012 abstract: 0.2-2 mm/yr in Turkey (6-65 km2), 1-10 mm/yr in Italy; Psi_A 1e-7 to >2e-6 /yr, C = Psi_A sqrt(A)
    for &a_km2 in &[6.0f64, 10.0, 30.0, 65.0] {
        let c = set.k[Lith::Carbonate as usize] * pow(a_km2 * 1.0e6, set.m) * 1.0e3;
        let psi_a_equiv = c * 1.0e-3 / libm::sqrt(a_km2 * 1.0e6);
        println!("[river:knick] carbonate at A = {a_km2:>4} km2 (runoff factor 1): C = K A^m = {c:.2} mm/yr (= Psi_A {psi_a_equiv:.1e} /yr at unit stream power); measured: Turkey 0.2-2, Italy 1-10 mm/yr (Whittaker & Boulton 2012)");
    }
    // Rosenbloom & Anderson 1994: v = alpha A with alpha = 5-7e-7 m^-1 kyr^-1: at 10 km2 (A in m2)
    println!("[river:knick] Rosenbloom & Anderson: v = {:.1}-{:.1} mm/yr at A = 10 km2 (their m = n = 1)", 5.0e-7 * 1.0e7, 7.0e-7 * 1.0e7);
    // Mackey et al. 2014 (young-lava-erosion.md): Kauai channels 20-30 m/Myr: the lava class at a slope of 0.03 and 20 km2
    let e = set.k[Lith::Lava as usize] * pow(20.0e6, set.m) * 0.03 * 1.0e6;
    println!("[river:knick] lava class at A = 20 km2, S = 0.03: E = {e:.0} m/Myr (Mackey 2014: 20-30 m/Myr at the waterfall lip; S and A here are Mine, not read)");
    // the time a front takes to climb 100 km of a river of 1000 km2 at the end: the epoch's 20 Myr
    for l in LITHS {
        let c = set.k[l as usize] * pow(1.0e9, set.m);
        println!("[river:knick] {:>14}: C at 1000 km2 = {c:.2e} m/yr -> {:.1} km in an epoch of 20 Myr", l.label(), c * 20.0e6 * 1.0e-3);
    }
}

#[test]
fn hack_and_the_slope_area_of_the_d8_network_of_seed_22_are_printed() {
    use super::super::realm::{drain_map, Settings as RealmSettings, World};
    use crate::world::geology::{H, W};
    let set = RealmSettings::default();
    let w = World::of_seed(22, &set);
    for &t in &[0usize, 8, 16, 23] {
        let above = &w.above[t];
        let d = drain_map(above, 0.3, &set);
        let skip: Vec<bool> = above.iter().map(|&a| a <= 0).collect();
        let net = Net { w: W as usize, h: H as usize, height: above, down: &d.down, area_km2: &d.area, skip: &skip };
        let ord = net.downstream_order();
        let main = main_stream_km(&net, &ord);
        let hack = hack_fit(&net, &ord, &main, 25);
        let level = filled(&net, &ord);
        let sa = slope_area(&net, &ord, &level, 4, 0.45, 20);
        if let Some((c, h, r2)) = hack {
            println!("[river:hack] e{t:2}: L = {c:.2} A^{h:.2} km (r2 {r2:.2}) over cells of 25 km2 and more; Hack 1957: 1.27 A^0.6 (1.4 A^0.6 in miles); Rigon 1996: 0.5-0.6, Muller 0.47-0.6; slope-area of the map's own ground: {sa:?}");
            assert!(h > 0.3 && h < 1.0, "Hack exponent {h}");
        }
    }
}

#[test]
fn the_depth_the_bed_keeps_is_what_it_cut_less_what_the_ground_lost_and_never_negative() {
    assert_eq!(deepen(0.0, 100.0, 40.0), 60.0);
    assert_eq!(deepen(50.0, 10.0, 200.0), 0.0, "the ground falls into its own canyon");
    assert_eq!(deepen(500.0, 0.0, 0.0), 500.0);
    let set = Set::default();
    assert!((set.top_width_m(10.0, 100.0) - (10.0 + 200.0 / libm::tan(30.0f64.to_radians()))).abs() < 1e-9);
}

#[test]
fn the_epochs_incision_does_not_depend_on_the_number_of_implicit_steps_beyond_a_few_percent() {
    // a river of 400 km, a mouth 200 m over the sea and a bed rising 3 m a km, K A^m (the celerity) from 6 mm/yr at the mouth to 0.1 mm/yr at the head, over
    // an epoch of 20 Myr: the bed after 100 steps (the realm's) against 2000
    let n_cells = 400;
    let (h, d, a) = row(n_cells, 3.0, 200.0);
    let skip = vec![false; h.len()];
    let net = net(h.len(), &h, &d, &a, &skip);
    let ord = net.downstream_order();
    let level = filled(&net, &ord);
    let z0 = start_bed(&net, &ord, &level, &vec![0.0f32; h.len()]);
    let ka: Vec<f64> = (0..h.len()).map(|x| if x == 0 { 0.0 } else { (1.0e-4 + 6.0e-3 * (1.0 - x as f64 / n_cells as f64)) / 1000.0 }).collect();
    let run = |steps: usize| {
        let mut z = z0.clone();
        incise(&net, &ord, &ka, 1.0, 20.0e6, steps, &mut z);
        z
    };
    let (z100, z2000) = (run(100), run(2000));
    let worst = (1..h.len()).map(|i| (z100[i] - z2000[i]).abs()).fold(0.0, f64::max);
    let inc: f64 = (1..h.len()).map(|i| z0[i] - z2000[i]).sum::<f64>();
    let inc100: f64 = (1..h.len()).map(|i| z0[i] - z100[i]).sum::<f64>();
    println!("[river:steps] 100 steps against 2000: the bed differs by at most {worst:.1} m; the river's total cut {inc100:.0} / {inc:.0} m x cells ({:+.2} %)", 100.0 * (inc100 / inc - 1.0));
    assert!((inc100 / inc - 1.0).abs() < 0.05);
}

#[test]
fn the_discharge_field_is_the_runoff_summed_down_the_network_and_with_one_runoff_the_area_times_it() {
    let (h, d, a) = row(30, 5.0, 3.0);
    let skip = vec![false; h.len()];
    let net = net(h.len(), &h, &d, &a, &skip);
    let ord = net.downstream_order();
    // one runoff: Q = area x runoff
    let q = discharge_field(&net, &ord, &vec![0.3; h.len()]);
    for i in 1..h.len() {
        let want = discharge_m3_s(f64::from(a[i]), 0.3);
        assert!((q[i] - want).abs() <= 1e-9 * want, "cell {i}: {} against {want}", q[i]);
    }
    // a wetter head (the top 10 cells at 1.0 m/yr): the mouth carries the sum
    let mut r = vec![0.3; h.len()];
    for x in 21..=30 {
        r[x] = 1.0;
    }
    let q2 = discharge_field(&net, &ord, &r);
    let want = discharge_m3_s(20.0, 0.3) + discharge_m3_s(10.0, 1.0);
    assert!((q2[1] - want).abs() <= 1e-9 * want, "{} against {want}", q2[1]);
}
