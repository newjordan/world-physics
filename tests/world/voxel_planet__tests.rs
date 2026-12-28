use super::*;
use std::sync::OnceLock;

fn planet() -> &'static Planet {
    static P: OnceLock<Planet> = OnceLock::new();
    P.get_or_init(|| Planet::of_seed(22, 24, Spec::default()))
}

fn at(d: V3, r: f64) -> V3 {
    [d[0] * r, d[1] * r, d[2] * r]
}

/// On the realm's map the planet is the realm, voxel for voxel: from 200 m over its ground to its floor, every point
/// of a grid of map points reads what the realm's own column holds there; the projection takes each map point back to
/// itself.
#[test]
fn on_the_map_the_planet_is_the_realm() {
    let p = planet();
    let (mw, mh) = Planet::map_m();
    let mut checked = 0usize;
    for j in 0..11 {
        for i in 0..13 {
            let (mx, my) = ((i as f64 + 0.37) * mw / 13.0, (j as f64 + 0.61) * mh / 11.0);
            let d = p.dir_of_map(mx, my);
            match p.where_is(d) {
                Where::Realm(x, y) => assert!((x - mx).abs() < 1e-3 && (y - my).abs() < 1e-3, "({mx}, {my}) came back as ({x}, {y})"),
                w => panic!("({mx}, {my}) fell at {w:?}"),
            }
            let col = p.realm.column(mx, my, true);
            let mut z = col.ground.max(col.water_top.max(0.0)) + 200.0;
            while z > p.realm.spec.z_floor_m {
                // the height the planet itself reads back from the point (the round trip through the radius moves it by
                // ~1e-9 m, which matters only on a bed's integer-metre edge)
                let q = at(d, p.radius_m + z);
                let zq = dot(q, q).sqrt() - p.radius_m;
                assert_eq!(p.mat_at(q), p.realm.mat_in(&col, zq), "map ({mx:.0}, {my:.0}) at {z:.1} m");
                z -= 37.3;
                checked += 1;
            }
        }
    }
    println!("[planet] {checked} points on the map read as the realm's own");
}

/// The sea is under the sea's sphere and nowhere else; the middle is core; the ground under the crust is mantle; the
/// air is over the ground.
#[test]
fn the_ball_is_core_mantle_crust_sea_and_air() {
    let p = planet();
    assert_eq!(p.mat_at([0.0, 0.0, 0.0]), INNER_CORE);
    let (mut sea, mut land) = (0usize, 0usize);
    for k in 0..4000u64 {
        // a direction from a seeded spiral (judgment: any even spread)
        let z = 1.0 - 2.0 * (k as f64 + 0.5) / 4000.0;
        let t = k as f64 * 2.399_963_229_728_653;
        let r = (1.0 - z * z).sqrt();
        let d = [r * t.cos(), r * t.sin(), z];
        let g = p.ground_m(d);
        let over = p.mat_at(at(d, p.radius_m + g + 30.0));
        if g < -30.0 {
            assert_eq!(over, SEA, "over sea floor at {g:.0} m is sea");
            sea += 1;
        } else if g > 0.0 {
            assert_eq!(over, AIR, "over land at {g:.0} m is air");
            land += 1;
        }
        assert_eq!(p.mat_at(at(d, p.radius_m + g.max(0.0) + 50.0)), AIR, "over the sea's top is air");
        let deep = p.mat_at(at(d, p.radius_m - 150_000.0));
        assert!(p.d400_m > 150_000.0);
        assert_eq!(deep, MANTLE, "150 km down is mantle");
        let solid = p.mat_at(at(d, p.radius_m + g - 30.0));
        assert!(voxel::is_solid(solid) || solid == voxel::FRESH || solid == AIR, "30 m under the ground at {d:?}: {solid}");
    }
    // the layers in order down the realm's line: upper mantle, transition zone, lower mantle, outer core, inner core
    let down = |d: f64| p.mat_at(at(p.realm_at, p.radius_m - d));
    assert_eq!(down(p.d400_m - 10.0), MANTLE);
    assert_eq!(down(p.d400_m + 10.0), TRANSITION);
    assert_eq!(down(p.d670_m + 10.0), LOWER_MANTLE);
    assert_eq!(p.mat_at(at(p.realm_at, p.core_m + 10.0)), LOWER_MANTLE);
    assert_eq!(p.mat_at(at(p.realm_at, p.core_m - 10.0)), CORE);
    assert_eq!(p.mat_at(at(p.realm_at, p.inner_core_m - 10.0)), INNER_CORE);
    // on Earth's gravity the pressures put the 400 and the 670 at PREM's own depths, within 2 km
    let (e400, e670) = (P_400 / (RHO_ABOVE_400 * G_EARTH), P_670 / (RHO_ABOVE_670 * G_EARTH));
    assert!((e400 - 400e3).abs() < 2e3 && (e670 - 670e3).abs() < 2e3, "{e400} {e670}");
    println!(
        "[planet] 400 at {:.0} km, 670 at {:.0} km, inner core {:.0} km; radius {:.0} km, core {:.0} km, sea over {sea} of 4000 directions' ground, land under {land}; the realm at {:?} (lat, lon)",
        p.d400_m * 1e-3,
        p.d670_m * 1e-3,
        p.inner_core_m * 1e-3,
        p.radius_m * 1e-3,
        p.core_m * 1e-3,
        globe::lat_lon(p.realm_at)
    );
}

/// Off the map the ground goes from the map's edge to the globe's: at the edge it is the edge's height, and a seam's
/// width out it is the globe's.
#[test]
fn the_seam_runs_from_the_maps_edge_to_the_globes_ground() {
    let p = planet();
    let (mw, mh) = Planet::map_m();
    let mut worst = 0.0f64;
    for k in 0..40 {
        let my = (k as f64 + 0.5) * mh / 40.0;
        for &(mx, out) in &[(mw + 1.0, 1.0), (-1.0, -1.0)] {
            let d = p.dir_of_map(mx, my);
            let edge = p.realm.surface_m(if out > 0.0 { mw - 1e-6 } else { 0.0 }, my);
            let g = p.ground_m(d);
            worst = worst.max((g - edge).abs());
            let far = p.dir_of_map(mx + out * (SEAM_M + 10.0), my);
            assert_eq!(p.where_is(far), Where::Globe);
            assert!((p.ground_m(far) - p.globe_height(far)).abs() < 1e-9);
        }
    }
    assert!(worst < 5.0, "a metre past the edge the ground is within 5 m of the edge's ({worst:.2} m)");
    // the realm's edge against the globe's ground there, printed: how far the two simulations disagree
    let (mut diffs, mut n) = (0.0, 0);
    for k in 0..40 {
        let my = (k as f64 + 0.5) * mh / 40.0;
        for &mx in &[0.0, mw - 1e-6] {
            diffs += (p.realm.surface_m(mx, my) - p.globe_height(p.dir_of_map(mx, my))).abs();
            n += 1;
        }
    }
    println!("[planet] the realm's edge against the globe's ground: mean |difference| {:.0} m over {n} edge points (the seam blends it)", diffs / n as f64);
}

/// Chunks are the same every time; a chunk in the core is all core; one far above the ground is all air.
#[test]
fn chunks_are_the_same_every_time() {
    let p = planet();
    let n = CHUNK as i32;
    let surf = p.radius_m + p.ground_m(p.realm_at);
    let s = at(p.realm_at, surf);
    let (cx, cy, cz) = ((s[0] / p.spec.vox_m) as i32 / n, (s[1] / p.spec.vox_m) as i32 / n, (s[2] / p.spec.vox_m) as i32 / n);
    let a = p.chunk(cx, cy, cz);
    let b = p.chunk(cx, cy, cz);
    assert_eq!(a, b);
    assert!(p.chunk(0, 0, 0).mats.iter().all(|&m| m == INNER_CORE));
    let up = p.half_extent() / n + 2;
    assert!(p.chunk(0, 0, up).empty());
    println!("[planet] chunk ({cx}, {cy}, {cz}) at the realm's middle: {} solid of {}", a.mats.iter().filter(|&&m| voxel::is_solid(m)).count(), a.mats.len());
}

/// Off the realm the globe's crust carries its history's chemistry: the floor is its epoch's ridge MORB (a basalt: 45 to
/// 53 wt% SiO2 anhydrous, Le Bas et al. 1986's basalt field), arc crust the arc's melt; a continent's crust carries its
/// arc-made share; the mantle and the realm's own voxels have none.
#[test]
fn off_the_realm_the_crust_carries_its_history() {
    let p = planet();
    let t = std::time::Instant::now();
    let _ = p.chem();
    println!("[planet chem] the globe's chemistry made in {:.1} s ({} epochs)", t.elapsed().as_secs_f64(), p.chem().morb.len());
    let g = &p.globe;
    let mut seen = std::collections::BTreeMap::new();
    for c in (0..g.grid.centre.len()).step_by(7) {
        let d = g.grid.centre[c];
        if !matches!(p.where_is(d), Where::Globe) {
            continue;
        }
        let top = p.ground_m(d);
        let l = p.layers_at(d);
        // the middle of each layer of the column
        let mut depth = 0.0;
        for (i, th) in l.iter().enumerate() {
            if *th <= 1.0 {
                continue;
            }
            let z = top - (depth + 0.5 * th);
            depth += th;
            let Some(r) = p.globe_rock_at(at(d, p.radius_m + z)) else { panic!("no globe rock in layer {i} at cell {c}") };
            let key = format!("{:?}", r.layer);
            *seen.entry(key).or_insert(0usize) += 1;
            assert_eq!(r.mat, p.mat_at(at(d, p.radius_m + z)), "the rock and the voxel agree");
            match r.layer {
                GlobeLayer::Floor => {
                    let (ox, share) = r.made_of.expect("the floor has its MORB");
                    assert_eq!(share, 1.0);
                    let si = ox.anhydrous().get(Ox::SiO2);
                    assert!((45.0..53.0).contains(&si), "MORB at {si:.1} wt% SiO2");
                    assert!(r.col.kind == Kind::Ocean);
                }
                GlobeLayer::ArcCrust => assert_eq!(r.made_of.unwrap().1, 1.0),
                GlobeLayer::UpperCrust | GlobeLayer::LowerCrust | GlobeLayer::Sediment => {
                    let s = r.made_of.unwrap().1;
                    assert!((0.0..=1.0).contains(&s), "an arc-made share {s}");
                }
                GlobeLayer::Mantle => panic!("a layer's middle in the mantle"),
            }
        }
        // a continent's upper third is its upper crust
        if l[1] > 1.0 && p.globe.parcel_at(d).kind == Kind::Continent {
            let r = p.globe_rock_at(at(d, p.radius_m + top - l[0] - l[1] / 6.0)).expect("upper crust");
            assert_eq!(r.layer, GlobeLayer::UpperCrust);
            *seen.entry("UpperCrust".to_string()).or_insert(0usize) += 1;
        }
        let deep = p.globe_rock_at(at(d, p.radius_m + top - depth - 5_000.0)).expect("the mantle under the crust");
        assert_eq!(deep.layer, GlobeLayer::Mantle);
        assert!(deep.made_of.is_none());
        assert!(p.globe_rock_at(at(d, p.radius_m + top.max(0.0) + 100.0)).is_none(), "nothing above the ground");
    }
    println!("[planet chem] layers seen: {seen:?}");
    assert!(seen.contains_key("Floor") && seen.contains_key("LowerCrust"), "the sample saw floor and continent");
    // the realm's own voxels are the realm's
    let (mw, mh) = Planet::map_m();
    let d = p.dir_of_map(0.5 * mw, 0.5 * mh);
    assert!(p.globe_rock_at(at(d, p.radius_m - 10.0)).is_none());
    // el_of_oxides keeps the oxygen of the formulas: a pure SiO2 is a third Si
    let si = el_of_oxides(&Oxides::from_pairs(&[(Ox::SiO2, 100.0)]));
    let k = ELS.iter().position(|&e| e == El::Si).unwrap();
    assert!((si[k] - 1.0 / 3.0).abs() < 1e-12);
}

/// Version 6: the planet reads the globe's margins: at every grid cell the planet's class is the globe's own, each of
/// land, shelf, slope and deep floor is there, and a point's `GlobeRock` carries the class of its cell.
#[test]
fn the_planet_reads_the_globes_margins() {
    let p = planet();
    let r2 = p.radius_m * p.radius_m;
    let mut share = std::collections::HashMap::new();
    for c in 0..p.globe.grid.centre.len() {
        let d = p.globe.grid.centre[c];
        let m = p.margin_at(d);
        assert_eq!(m, p.globe.margin(c), "cell {c}");
        *share.entry(format!("{m:?}")).or_insert(0.0) += p.globe.grid.sr[c] * r2 / (4.0 * std::f64::consts::PI * r2);
        if c % 97 == 0 && p.where_is(d) == Where::Globe {
            if let Some(r) = p.globe_rock_at(at(d, p.radius_m + p.ground_m(d) - 10.0)) {
                assert_eq!(r.col.margin, m, "the rock's column at cell {c}");
            }
        }
    }
    println!("[planet margins] {share:.3?}");
    for k in ["Land", "Shelf", "Slope", "Deep"] {
        assert!(share.get(k).copied().unwrap_or(0.0) > 0.0, "no {k} on the planet");
    }
}
