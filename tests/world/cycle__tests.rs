//! LIVE CYCLE tests and the seed-22 run (`cargo test --release --lib world::cycle::tests -- --ignored` for the demos).

use std::sync::Arc;

use crate::world::makeup::{bake_path, bake_path_v2, bake_path_wt2, Bake, Makeup};

/// Seed 22's makeup from its bake on disk (as the react tests read it: never bakes).
fn mk22() -> Makeup {
    // `CY_BAKE`: the bake's file elsewhere (a remote host's copy)
    let own = std::env::var("CY_BAKE").ok().map(std::path::PathBuf::from);
    for p in own.into_iter().chain([bake_path_wt2(22, 8), bake_path(22, 8), bake_path_v2(22, 8)]) {
        if let Some(b) = std::fs::read(&p).ok().and_then(|b| Bake::from_bytes(&b)) {
            return Makeup::of_bake(b);
        }
    }
    panic!("no bake of seed 22");
}

fn voxels22() -> crate::world::voxel::Voxels {
    // `CY_FINE`: the fine tiles' cache elsewhere (a remote host's copy)
    let dir = std::env::var("CY_FINE").unwrap_or_else(|_| "target/planet-cache/fine-cache".into());
    crate::world::voxel::Voxels::new(crate::world::settings::Settings::of(22), crate::world::voxel::Spec::default()).with_fine(Some(dir.into()))
}

/// Where the island's own lava (its flow beds named hawaiite) meets the sea: every chemistry column whose youngest flow bed is
/// hawaiite, with the voxel ground at its middle. Prints; asserts nothing.
#[test]
#[ignore]
fn probe_hawaiite_coast() {
    use crate::world::chem::realm::Kind as BedKind;
    use crate::world::makeup::Source as CSource;
    let mk = Arc::new(mk22());
    let vox = voxels22();
    let mut n = 0;
    for (ci, col) in mk.strata.cols.iter().enumerate() {
        let Some((bi, _)) = col.beds.iter().enumerate().rev().find(|(_, b)| b.kind == BedKind::Flow) else { continue };
        let Some(c) = mk.comps.iter().find(|c| matches!(c.source, CSource::Bed(x, y) if x as usize == ci && usize::from(y) == bi)) else { continue };
        if !c.name.contains("hawaiite") {
            continue;
        }
        let (mx, my) = ((col.at.0 as f64 + 0.5) * 1000.0, (col.at.1 as f64 + 0.5) * 1000.0);
        let g = vox.ground_m(mx, my);
        n += 1;
        eprintln!("col {ci} at {:?} ({mx:.0}, {my:.0}) ground {g:.1} m: bed {bi} {} rho {:.0}", col.at, c.name, c.density);
    }
    eprintln!("{n} columns with a hawaiite flow on top");
}

/// The names of the realm's flow beds and of every composition naming hawaiite (prints).
#[test]
#[ignore]
fn probe_flow_names() {
    use crate::world::chem::realm::Kind as BedKind;
    use crate::world::makeup::Source as CSource;
    let mk = mk22();
    let mut names: std::collections::BTreeMap<String, usize> = Default::default();
    for (ci, col) in mk.strata.cols.iter().enumerate() {
        for (bi, b) in col.beds.iter().enumerate() {
            if b.kind != BedKind::Flow {
                continue;
            }
            if let Some(c) = mk.comps.iter().find(|c| matches!(c.source, CSource::Bed(x, y) if x as usize == ci && usize::from(y) == bi)) {
                *names.entry(c.name.clone()).or_insert(0) += 1;
            }
        }
    }
    for (n, k) in &names {
        eprintln!("flow bed {k:5} {n}");
    }
    let mut hw: std::collections::BTreeMap<String, usize> = Default::default();
    for c in &mk.comps {
        if c.name.contains("awaiit") {
            *hw.entry(format!("{} {:?}", c.name, std::mem::discriminant(&c.source))).or_insert(0) += 1;
        }
    }
    for (n, k) in &hw {
        eprintln!("hawaiite comp {k:5} {n}");
    }
    eprintln!("grid_n {} cols {}", mk.strata.grid_n, mk.strata.cols.len());
}

/// Every chemistry column holding a hawaiite bed: where, its voxel ground, its beds top down (prints).
#[test]
#[ignore]
fn probe_hawaiite_columns() {
    use crate::world::makeup::Source as CSource;
    let mk = mk22();
    let vox = voxels22();
    for (ci, col) in mk.strata.cols.iter().enumerate() {
        let names: Vec<(usize, String)> = col
            .beds
            .iter()
            .enumerate()
            .filter_map(|(bi, _)| mk.comps.iter().find(|c| matches!(c.source, CSource::Bed(x, y) if x as usize == ci && usize::from(y) == bi)).map(|c| (bi, c.name.clone())))
            .collect();
        if !names.iter().any(|(_, n)| n.contains("awaiit")) {
            continue;
        }
        let (mx, my) = ((col.at.0 as f64 + 0.5) * 1000.0, (col.at.1 as f64 + 0.5) * 1000.0);
        let top: Vec<String> = names.iter().rev().take(4).map(|(b, n)| format!("{b}:{n}")).collect();
        eprintln!("col {ci} at {:?} ground {:.1} m: {}", col.at, vox.ground_m(mx, my), top.join(" | "));
    }
}

/// The ground round the island's coastal column (180, 36): a coarse map of heights (prints), and the shore points along rows.
#[test]
#[ignore]
fn probe_island_coast() {
    let vox = voxels22();
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
    let (cx, cy) = (env("CY_X", 180_500.0), env("CY_Y", 36_500.0));
    let step = env("CY_STEP", 250.0);
    for j in -12..=12 {
        let y = cy + j as f64 * step;
        let row: Vec<String> = (-12..=12).map(|i| format!("{:5.0}", vox.ground_m(cx + i as f64 * step, y))).collect();
        eprintln!("y {y:7.0}: {}", row.join(""));
    }
    let a = crate::world::atmos::Atmos::realm(&crate::world::settings::Settings::of(22), crate::world::atmos::realm::Place::SEED_22, 4000.0);
    let k = a.kind_at(cx, cy);
    eprintln!("the weather's cell at the column: {k:?}, its ground {:.0} m", a.ground_height_at(cx, cy));
}

/// LIVE CYCLE v3: where the island's coast drops steeply. The ground on a `CY_SCAN_STEP` (25 m) grid over a box `CY_SCAN_R` (4 km) each side of
/// (`CY_X`, `CY_Y`); every land point with sea next to it along an axis is a shore point facing that way; the depth the realm's own bathymetry
/// reaches 25, 50, 100 and 200 m out from it along that axis, the youngest flow bed of its chemistry column, and the shore points sorted by the
/// depth at 50 m (prints the 40 steepest, and the depths along the v2 site's row for comparison).
#[test]
#[ignore]
fn probe_steep_coast() {
    use crate::world::chem::realm::Kind as BedKind;
    use crate::world::makeup::Source as CSource;
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
    let vox = voxels22();
    let mk = mk22();
    let (cx, cy) = (env("CY_X", 180_500.0), env("CY_Y", 36_500.0));
    let (r, st) = (env("CY_SCAN_R", 4000.0), env("CY_SCAN_STEP", 25.0));
    let n = (2.0 * r / st) as usize + 1;
    let x0 = cx - r;
    let y0 = cy - r;
    // `CY_ROCK=1`: the rock's own surface under the sea (no beach sand)
    let rock_only = env("CY_ROCK", 0.0) > 0.0;
    let g: Vec<f64> = (0..n * n).map(|c| vox.ground_m(x0 + (c % n) as f64 * st, y0 + (c / n) as f64 * st)).collect();
    let mut found: Vec<(f64, f64, f64, &str, [f64; 4], String)> = Vec::new();
    for j in 0..n {
        for i in 0..n {
            if g[j * n + i] < 0.0 {
                continue;
            }
            for (di, dj, name) in [(1i64, 0i64, "east"), (-1, 0, "west"), (0, 1, "south"), (0, -1, "north")] {
                let (a, b) = (i as i64 + di, j as i64 + dj);
                if a < 0 || b < 0 || a >= n as i64 || b >= n as i64 || g[b as usize * n + a as usize] >= 0.0 {
                    continue;
                }
                let (x, y) = (x0 + i as f64 * st, y0 + j as f64 * st);
                // the rock under the beach's sand (`Voxels::ground_and_sand`: the sand fills the shoreface to Dean's profile where the rock lies deeper)
                let rock = |x: f64, y: f64| {
                    let (gg, sand) = vox.ground_and_sand(x, y);
                    gg - sand
                };
                let d: [f64; 4] = [25.0, 50.0, 100.0, 200.0].map(|m| if rock_only { rock(x + di as f64 * (0.5 * st + m), y + dj as f64 * (0.5 * st + m)) } else { vox.ground_m(x + di as f64 * (0.5 * st + m), y + dj as f64 * (0.5 * st + m)) });
                let bed = mk
                    .column_of(x, y)
                    .and_then(|ci| {
                        let col = &mk.strata.cols[ci as usize];
                        let (bi, _) = col.beds.iter().enumerate().rev().find(|(_, b)| b.kind == BedKind::Flow)?;
                        mk.comps.iter().find(|c| matches!(c.source, CSource::Bed(x, y) if x == ci && usize::from(y) == bi)).map(|c| format!("col {ci}: {}", c.name))
                    })
                    .unwrap_or_else(|| "-".into());
                found.push((d[1], x, y, name, d, bed));
            }
        }
    }
    found.sort_by(|a, b| a.0.total_cmp(&b.0));
    eprintln!("{} shore points in {:.0} km2", found.len(), (2.0 * r / 1000.0).powi(2));
    for f in found.iter().take(40) {
        eprintln!("({:.0}, {:.0}) facing {:5}: depth at 25/50/100/200 m out {:.1} / {:.1} / {:.1} / {:.1} m; {}", f.1, f.2, f.3, f.4[0], f.4[1], f.4[2], f.4[3], f.5);
    }
    let v2 = found.iter().filter(|f| (f.1 - 180_500.0).abs() < 2.0 * st && f.3 == "north" && (f.2 - cy).abs() < 1000.0).collect::<Vec<_>>();
    for f in v2 {
        eprintln!("v2's site row: ({:.0}, {:.0}) facing {}: {:.1} / {:.1} / {:.1} / {:.1} m; {}", f.1, f.2, f.3, f.4[0], f.4[1], f.4[2], f.4[3], f.5);
    }
}

/// The island's own lava: its oxides (`chem::island`'s `lava_oxides`), its GRD lava at the vent (`chem::tube::lava_of`), the tubes its rows made, and
/// the tube a 4 m3/s eruption makes at the rows' slopes (prints).
#[test]
#[ignore]
fn probe_island_lava() {
    use crate::world::chem::{island, tube};
    let t0 = std::time::Instant::now();
    let led = island::run(22, 200_000.0, 10_000.0, &island::Settings::default());
    eprintln!("island run {:.1} s; error {:?}", t0.elapsed().as_secs_f64(), led.error);
    eprintln!("primary {} lava oxides {:?}", led.primary, led.lava_oxides);
    let ox = island_oxides(&led);
    let set = tube::Set::default();
    let lava = tube::lava_of(&set, &ox).expect("a lava");
    eprintln!("lava: MgO {:.2} wt%, vent {:.0} C, log10 eta melt {:.2}, apparent {:.0} Pa s, in GRD range {}", lava.mgo_wt, lava.t_c, lava.log10_eta_melt, lava.eta_app_pa_s, lava.in_range);
    for r in &led.rows {
        let t = &r.tube;
        eprintln!(
            "step {:2} t_erupt {:.0} C eta {:.2}: tube Q {:.3} slope {:.2} {} {:?} len {:.0} m cooling {:.2} C/km",
            r.step, r.t_erupt_c, r.log10_eta_pa_s, t.q_m3_s, t.slope_deg, if t.pahoehoe { "pahoehoe" } else { "aa" }, t.no_tube, t.length_m, t.cooling_c_km
        );
    }
    for slope in [1.0, 2.0, 3.0, 5.0] {
        let f = tube::form(&set, &lava, 4.0, slope, f64::INFINITY, 9.81);
        eprintln!("4 m3/s on {slope} deg: q_crit {:.2}, {:?}, length {:.0} m by {}, cooling {:.2} C/km", f.q_crit_m3_s, f.no_tube, f.length_m, f.length_by, f.cooling_c_km);
    }
}

/// The island's lava as oxides (its anhydrous table by name).
fn island_oxides(led: &crate::world::chem::island::Ledger) -> crate::world::chem::oxide::Oxides {
    use crate::world::chem::oxide::{Oxides, OXES};
    let pairs: Vec<_> = led.lava_oxides.iter().filter_map(|(n, w)| OXES.iter().find(|o| o.name() == *n).map(|&o| (o, *w))).collect();
    Oxides::from_pairs(&pairs)
}

// ---------------------------------------------------------------------------------------------------------------------------------------------
// The seed-22 site: the island's coast at column 142 (its hawaiite pillow lavas and hyaloclastites), the island's own lava down its own tube
// ---------------------------------------------------------------------------------------------------------------------------------------------

use super::*;
use crate::world::liquid::{props::Ambient, Kind as LKind, Liquids, Region, Source};

const OUT_DEFAULT: &str = "target/experiments/cycle";

/// Where the runs write (`CY_OUT` on a remote host).
static OUT: std::sync::LazyLock<String> = std::sync::LazyLock::new(|| std::env::var("CY_OUT").unwrap_or_else(|_| OUT_DEFAULT.to_string()));

/// The world at a point: its material and composition, cached per point (`Makeup::comp_in` over the voxels' column; the react tests' `world_fn`).
fn world_fn(v: Arc<crate::world::voxel::Voxels>, mk: Arc<Makeup>) -> Arc<dyn Fn([f64; 3]) -> (crate::world::voxel::Mat, crate::world::makeup::CompId) + Send + Sync> {
    let cache: std::sync::Mutex<std::collections::HashMap<[i64; 3], (u8, u16)>> = Default::default();
    Arc::new(move |p: [f64; 3]| {
        let key = [(p[0] * 8.0).round() as i64, (p[1] * 8.0).round() as i64, (p[2] * 8.0).round() as i64];
        if let Some(&x) = cache.lock().unwrap().get(&key) {
            return x;
        }
        let col = v.column(p[0], p[1], true);
        let m = v.mat_in(&col, p[2]);
        let id = mk.comp_in(m, p[0], p[1], p[2], col.ground - p[2], crate::world::makeup::wet_of_column(&col));
        cache.lock().unwrap().insert(key, (m, id));
        (m, id)
    })
}

/// How a site is set.
#[derive(Clone, Copy, Debug)]
struct SiteCfg {
    /// Cell, m; the region's columns along x and along y.
    h: f64,
    nx: usize,
    ny: usize,
    /// The lava's flow, m3/s (None: the island's own tube flow).
    q_m3_s: Option<f64>,
    /// The weather on (its realm at 4 km, a world day of spin-up) and its twin.
    air: bool,
    twin: bool,
    /// The box's air's height, m over the region's floor.
    air_top_m: f64,
    /// Liquid seconds per `Liquids::step` call (the gas steps once a call).
    chunk_s: f64,
    /// The vent's distance inland of the shore, m.
    inland_m: f64,
    /// The box's air's cell, m (a whole number of the liquid's cells).
    gas_m: f64,
    /// LIVE CYCLE v2: gas cells of open air each side of the region (`Gas::pad`), and the gas box's sides open (`Gas::open_sides`)
    gas_pad: usize,
    open_sides: bool,
    /// LIVE CYCLE v2: the coast's rock takes the young flow's porosity (`cycle::coast_pores`)
    coast_pores: bool,
    /// LIVE CYCLE v2: steam made at the lava's face (`Liquids::film_boil`)
    film_boil: bool,
    /// LIVE CYCLE v2: the shore acts (`Cycle::shore_settle`)
    shore: bool,
    /// The region's reach south (inland) of the vent, m.
    south_m: f64,
    /// LIVE CYCLE v3's switches (all off: v2's site and physics, bit for bit).
    v3: V3,
    /// LIVE CYCLE v4's switches (all off: v3's, bit for bit).
    v4: V4,
}

/// LIVE CYCLE v4's switches for a site (`Default`: all off). `CY_V4=1` turns them all on (and every v3 switch with them), each overridable.
#[derive(Clone, Copy, Debug, Default)]
struct V4 {
    /// Water past its boil flashes wherever it stands (`Liquids::flash`; `CY_FLASH`).
    flash: bool,
    /// The clasts avalanche down the front to rest at their repose and lie at their packing (`Liquids::clast_repose`, `clast_packing`; `CY_REPOSE`).
    repose: bool,
    /// Benches fail on their foundation, and their collapse opens the lava to the sea (`Cycle::bench_on`; `CY_BENCH`).
    bench: bool,
    /// The side walls let the lava out (`Liquids::lava_walls`; `CY_WALLS`).
    walls: bool,
    /// The steam rises as a moist plume of its own (`Gas::mtt`; `CY_MTT`).
    mtt: bool,
    /// Each column's ground water a Ghyben-Herzberg lens over the sea's (`Ground::lens`; `CY_GH`).
    lens: bool,
}

impl V4 {
    fn from_env() -> V4 {
        let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
        let on = env("CY_V4", 0.0);
        V4 { flash: env("CY_FLASH", on) > 0.0, repose: env("CY_REPOSE", on) > 0.0, bench: env("CY_BENCH", on) > 0.0, walls: env("CY_WALLS", on) > 0.0, mtt: env("CY_MTT", on) > 0.0, lens: env("CY_GH", on) > 0.0 }
    }
    fn all() -> V4 {
        V4 { flash: true, repose: true, bench: true, walls: true, mtt: true, lens: true }
    }
}

/// LIVE CYCLE v3's switches for a site (`Default`: all off).
#[derive(Clone, Copy, Debug, Default)]
struct V3 {
    /// The coast's column point (None: v2's, column 142 at (180 500, 36 500)): the shore is found walking north from 300 m south of it.
    at: Option<(f64, f64)>,
    /// The beach the voxels lay on every coast (`Voxels::ground_and_sand`: Dean's sand where the rock lies deeper, their judgment for a world
    /// with no wave climate) is not on this lava coast: the region's sand cells are open, sea water under the sea's level (`Liquids::open_to_sea`).
    no_sand: bool,
    /// Quench granulation from the contact's physics (`Liquids::granulate`), pahoehoe inflation (`Liquids::inflate`), littoral bursts
    /// (`Cycle::littoral_on`), the ground water's salt (`Ground::salt_on`: the fresh lens), the sea spray lifted with the steam
    /// (`Liquids::spray`), the face's boiling refilled from the water over it (`Liquids::boil_refill`).
    granulate: bool,
    inflate: bool,
    littoral: bool,
    lens: bool,
    spray: bool,
    refill: bool,
}

impl V3 {
    /// Every v3 switch on (`CY_V3=1`), each overridable (`CY_SAND`, `CY_GRAN`, `CY_INFL`, `CY_LITT`, `CY_LENS`, `CY_SPRAY`, `CY_REFILL`; `CY_SX`, `CY_SY` the
    /// coast's point).
    fn from_env() -> V3 {
        let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
        let on = env("CY_V3", 0.0).max(env("CY_V4", 0.0));
        let at = match (std::env::var("CY_SX").ok().and_then(|v| v.parse().ok()), std::env::var("CY_SY").ok().and_then(|v| v.parse().ok())) {
            (Some(x), Some(y)) => Some((x, y)),
            _ if on > 0.0 => Some(STEEP_AT),
            _ => None,
        };
        V3 {
            at,
            no_sand: env("CY_SAND", 1.0 - on) <= 0.0,
            granulate: env("CY_GRAN", on) > 0.0,
            inflate: env("CY_INFL", on) > 0.0,
            littoral: env("CY_LITT", on) > 0.0,
            lens: env("CY_LENS", on) > 0.0,
            spray: env("CY_SPRAY", on) > 0.0,
            refill: env("CY_REFILL", on) > 0.0,
        }
    }
}

/// LIVE CYCLE v3: the steep coast (`probe_steep_coast` with `CY_ROCK=1`, target/planet-cache/cycle3/steep-rock.log): the island's north-facing coast at
/// x 176 175-176 425 m, where its rock falls 15-27 m within 25 m of the shore, 29-40 m at 50 m, 35-47 m at 100 m (the realm's own rock under the
/// voxels' beach sand); the column point 150 m south of the shore.
const STEEP_AT: (f64, f64) = (176_300.0, 37_200.0);

struct Site {
    cy: Cycle,
    ground0: Vec<f64>,
    vent: [f64; 3],
    shore_y: f64,
    t_k: f64,
    q_m3_s: f64,
    water_t0: f64,
    log: String,
}

/// The island's lava, its tube and the site (see the module doc). The coast: walking north (map y down) from 300 m south of column 142's
/// middle along its x, the first column under the sea; the vent (the tube's mouth, `inland_m` of the shore: Edmonds & Gerlach 2006 saw lava
/// "emerging from tubes on the lava delta and flowing into the sea as several continuous streams", judgment: one stream from one mouth) at the
/// ground there; the region from 16 m south of the vent `ny` columns north over the sea.
fn site(sc: SiteCfg) -> Site {
    use crate::world::chem::{island, tube};
    let wall = std::time::Instant::now();
    let s = crate::world::settings::Settings::of(22);
    let mk = Arc::new(mk22());
    let vox = Arc::new(voxels22());
    let mut log = String::new();
    // the island's lava: its oxides, GRD at its own vent temperature, its tube's flow and cooling
    let led = island::run(22, 200_000.0, 10_000.0, &island::Settings::default());
    let ox = island_oxides(&led);
    let tset = tube::Set::default();
    let lava = tube::lava_of(&tset, &ox).expect("the island's lava has a model");
    let row = led.rows.iter().rev().find(|r| r.tube.erupted && r.tube.pahoehoe && r.tube.length_m > 0.0).expect("an eruption with a tube");
    let q = sc.q_m3_s.unwrap_or(row.tube.q_m3_s);
    let formed = tube::form(&tset, &lava, q, row.tube.slope_deg, row.tube.length_m, Ambient::of_world(&s, true).g);
    let t_c = lava.t_c - formed.cooling_c_km * row.tube.length_m / 1000.0;
    let t_k = t_c + 273.15;
    // the coast at column 142 (LIVE CYCLE v3: or the site's own point)
    let (cx, cy0) = sc.v3.at.unwrap_or((180_500.0, 36_500.0));
    // LIVE CYCLE v3: the rock's own surface where the coast has no beach (`V3::no_sand`)
    let ground_at = |x: f64, y: f64| {
        if sc.v3.no_sand {
            let (g, sand) = vox.ground_and_sand(x, y);
            g - sand
        } else {
            vox.ground_m(x, y)
        }
    };
    let mut shore_y = None;
    let mut y = cy0 + 300.0;
    while y > cy0 - 600.0 {
        if ground_at(cx, y) < 0.0 {
            shore_y = Some(y);
            break;
        }
        y -= 1.0;
    }
    let shore_y = shore_y.expect("a shore north of the site's point");
    let vent_y = shore_y + sc.inland_m;
    let h = sc.h;
    let x0 = (cx - 0.5 * sc.nx as f64 * h).floor();
    let y1 = vent_y + sc.south_m;
    let y0 = (y1 - sc.ny as f64 * h).floor();
    let mut gmin = f64::INFINITY;
    let mut gmax = f64::NEG_INFINITY;
    let mut ground0 = vec![0.0; sc.nx * sc.ny];
    for j in 0..sc.ny {
        for i in 0..sc.nx {
            let g = ground_at(x0 + (i as f64 + 0.5) * h, y0 + (j as f64 + 0.5) * h);
            ground0[j * sc.nx + i] = g;
            gmin = gmin.min(g);
            gmax = gmax.max(g);
        }
    }
    let vent_g = ground_at(cx, vent_y);
    let z0 = ((gmin - 2.0 * h) / h).floor() * h;
    let top = vent_g + 16.0;
    let nz = ((top - z0) / h).ceil() as usize;
    let region = Region { x0, y0, z0, h, n: [sc.nx, sc.ny, nz] };
    // the rock the island's lava makes here: column 142's own hawaiite (its pillow lava's composition and density)
    let ci = mk.column_of(cx, cy0).expect("the site's column");
    let comp = {
        use crate::world::makeup::Source as CSource;
        let col = &mk.strata.cols[ci as usize];
        (0..col.beds.len()).rev().find_map(|bi| mk.comps.iter().find(|c| matches!(c.source, CSource::Bed(x, y) if x == ci && usize::from(y) == bi) && c.name.contains("awaiit")).cloned())
    };
    let solid_rho = comp.as_ref().map_or(2800.0, |c| c.density);
    let melt = crate::world::liquid::props::Melt::of_oxides(ox, solid_rho);
    let amb = Ambient::of_world(&s, true);
    let mut l = Liquids::from_world(&vox, region, amb, melt);
    l.flow_comp = comp.clone();
    // LIVE CYCLE v3: no beach on the lava's coast: the sand cells open, sea water under the sea's level (the seed: before the books start)
    let mut sand_opened = vec![false; region.cells()];
    if sc.v3.no_sand {
        let (n, g) = l.open_to_sea(crate::world::voxel::SAND, 0.0, &mut sand_opened);
        log.push_str(&format!("no beach on the lava's coast: {n} sand cells opened, {:.1} t of sea water in them\n", g as f64 / 1e6));
    }
    l.granulate = sc.v3.granulate;
    l.inflate = sc.v3.inflate;
    l.boil_refill = sc.v3.refill;
    l.spray = if sc.v3.spray { crate::world::liquid::props::SPRAY_PER_STEAM } else { 0.0 };
    // LIVE CYCLE v3: the air's frost guard with any v3 switch on (`Gas::frost_guard`)
    l.gas.frost_guard = sc.v3.granulate || sc.v3.inflate || sc.v3.littoral || sc.v3.lens || sc.v3.spray || sc.v3.refill || sc.v3.no_sand;
    // LIVE CYCLE v3: the lava's heat bounded on every path (`Liquids::heat_bounds`), with any v3 switch on (`CY_HB=0` turns it off)
    l.heat_bounds = l.gas.frost_guard && std::env::var("CY_HB").map_or(true, |v| v != "0");
    // LIVE CYCLE v4
    l.flash = sc.v4.flash;
    l.lava_walls = sc.v4.walls;
    // LIVE CYCLE v5 trace switches: the repose and the packing apart (`CY_PACK`, default with the repose; `CY_ANGLE` the repose angle, deg)
    {
        let e5 = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
        if sc.v4.repose {
            l.clast_repose = Some(e5("CY_ANGLE", crate::world::liquid::props::CLAST_REPOSE_DEG).to_radians().tan());
        }
        if e5("CY_PACK", if sc.v4.repose { 1.0 } else { 0.0 }) > 0.0 {
            l.clast_packing = Some(crate::world::liquid::props::CLAST_PACKING);
        }
    }
    let r_gas = ((sc.gas_m / h).round() as usize).max(1);
    let gnz = (sc.air_top_m / (h * r_gas as f64)).ceil() as usize;
    // LIVE CYCLE v2: steam at the lava's face (`Liquids::film_boil`), cell-size free
    l.film_boil = sc.film_boil;
    l.gas.pad = sc.gas_pad;
    l.gas.open_sides = sc.open_sides;
    l.gas.configure(&region, r_gas, gnz);
    if sc.v4.mtt {
        use crate::world::liquid::gas::{Mtt, MTT_ALPHA, MTT_ALPHA_WIND};
        l.gas.mtt = Some(Mtt { alpha_s: MTT_ALPHA, alpha_v: MTT_ALPHA_WIND, sea_z: -region.z0 });
    }
    let kg_s = q * l.melt.density;
    let vent = [cx, vent_y, vent_g + h];
    l.sources.push(Source { at: vent, kind: LKind::Lava, kg_s, t_k, from_s: 0.0, to_s: 1.0e9 });
    let water_t0 = l.amb.t_k;
    let mut seed = mk.seed_water(&vox, &region);
    if sc.coast_pores {
        let (n, kg) = crate::world::cycle::coast_pores(&mut seed, &l, &mk);
        eprintln!("coast pores: {n} rock cells take the young flow's porosity, {:.1} t of pore water", kg / 1000.0);
    }
    let gr = crate::world::liquid::ground::Ground::seed(&l, &seed);
    let sea = mk.chem.sea.clone().expect("sea");
    let mut rair = crate::world::react::air::Air::of_world(&s, Some(&sea));
    let mut r = crate::world::react::React::new(crate::world::react::Cfg { h, grain_m: 1.0e-3 }, rair.clone(), Arc::new(crate::world::react::overlay::Overlay::over(mk.clone())));
    let cp = crate::world::react::hook::Coupler::new(mk.clone(), world_fn(vox.clone(), mk.clone()));
    r.heat.props = Some(cp.heat_props(region));
    let mut w = crate::world::react::wire::Wire::new(l, gr, r, cp, mk.clone());
    w.liquid_chunk_s = sc.chunk_s;
    // the weather, a world day spun up; the box stands in its sea air 6 km north (offshore, upwind of the trades' coast: judgment)
    let t_air = std::time::Instant::now();
    let mk_air = || {
        let mut a = crate::world::atmos::Atmos::realm(&s, crate::world::atmos::realm::Place::SEED_22, 4000.0);
        a.step(9.0 * 3600.0);
        a
    };
    let air = if sc.air { Some(mk_air()) } else { None };
    let twin = if sc.air && sc.twin { Some(mk_air()) } else { None };
    let air_s = t_air.elapsed().as_secs_f64();
    let t_hcl = hcl_share();
    let mut cy = Cycle::new(w, air, twin, Opts { air_every_s: 60.0, lava_t_k: t_k, hcl_share: t_hcl, plume_rain: true });
    cy.shore_on = sc.shore;
    cy.littoral_on = sc.v3.littoral;
    cy.bench_on = sc.v4.bench;
    // LIVE CYCLE v7 (off): `CY_BENCH_PHI` deg, the clast foundation's friction angle for the bench's wedge (`Cycle::bench_phi_deg`)
    cy.bench_phi_deg = std::env::var("CY_BENCH_PHI").ok().and_then(|v| v.parse().ok());
    // LIVE CYCLE v7 (off): `CY_BENCH_FLOORS=1`, a crust of coherent set lava over the lava's rock is that rock's top for the bench's fronts (`Cycle::bench_floors`)
    cy.bench_floors = std::env::var("CY_BENCH_FLOORS").is_ok_and(|v| v == "1");
    // LIVE CYCLE v8 (off): `CY_BENCH_SHEETS=<m>`, the thinnest sheet of coherent set lava in a cell's floor (m) that counts as bench rock (`Cycle::bench_sheets`);
    // `CY_WAVE_CUT=1`, the waves undercut the clast foundation (`Cycle::wave_undercut`; `CY_WAVE_HS` m, `CY_PILE_SC` Pa)
    cy.bench_sheets = std::env::var("CY_BENCH_SHEETS").ok().and_then(|v| v.parse().ok());
    if std::env::var("CY_WAVE_CUT").is_ok_and(|v| v == "1") {
        let mut wc = crate::world::cycle::WaveCut::standard();
        wc.hs_m = std::env::var("CY_WAVE_HS").ok().and_then(|v| v.parse().ok()).unwrap_or(wc.hs_m);
        wc.sc_pa = std::env::var("CY_PILE_SC").ok().and_then(|v| v.parse().ok()).unwrap_or(wc.sc_pa);
        cy.wave_undercut = Some(wc);
    }
    // LIVE CYCLE v5 (all off): HCl rides the steam (CY_HCL_STEAM=1), the hydrolysis equilibrium holds the steam's HCl at this temperature, K (CY_HCL_EQ_K=373.15)
    let env5 = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
    // LIVE CYCLE v6: both are the cycle's defaults now (`Cycle::hcl_steam` on, `hcl_eq_k` = `HCL_EQ_K`); `CY_HCL_STEAM=0 CY_HCL_EQ_K=0` gives v4's HCl back
    if std::env::var("CY_HCL_STEAM").is_ok() {
        cy.hcl_steam = env5("CY_HCL_STEAM", 1.0) > 0.0;
    }
    // LIVE CYCLE v6 (off): the made hyaloclastite's pores are a fresh pile's (`Ground::pile_pores`): `CY_PORE_K` its permeability, m2 (`CY_PORE_PHI`: its porosity, 0.397)
    if let Ok(k) = std::env::var("CY_PORE_K") {
        let k: f64 = k.parse().expect("CY_PORE_K is a number");
        cy.w.gr.pile_pores = Some((env5("CY_PORE_PHI", 1.0 - crate::world::liquid::props::CLAST_PACKING), k));
    }
    if std::env::var("CY_HCL_EQ_K").is_ok() {
        cy.hcl_eq_k = env5("CY_HCL_EQ_K", 0.0);
    }
    cy.w.gr.salt_on = sc.v3.lens;
    // LIVE CYCLE v2: the sea's salt, per cell (the cells the voxels call sea), in the sea's own composition
    let salted = {
        let sea_book = crate::world::react::book::WaterBook::of_sea_moles(&sea.el, sea.kg, 1000.0);
        let [nx, ny, nz] = region.n;
        let mut is_sea = vec![false; nx * ny * nz];
        for j in 0..ny {
            for i in 0..nx {
                let c = region.centre(i, j, 0);
                let col = vox.column(c[0], c[1], true);
                for k in 0..nz {
                    let x = (k * ny + j) * nx + i;
                    is_sea[x] = vox.mat_in(&col, region.centre(i, j, k)[2]) == crate::world::voxel::SEA || sand_opened[x];
                }
            }
        }
        cy.salt_the_sea(&sea_book, &|i, j, k| is_sea[(k * ny + j) * nx + i])
    };
    if sc.v4.lens && cy.w.gr.salt_on {
        cy.w.gr.lens = Some(cy.sea_salt_mg_g);
    }
    let (ax, ay) = (cx, vent_y - 6000.0);
    if let Some(a) = cy.air.take() {
        cy.stand_in_air(&a, ax, ay, 10.0);
        let w = a.air_at(ax, ay, 10.0).wind;
        rair.wind_m_s = w[0].hypot(w[1]);
        cy.w.r.air.wind_m_s = rair.wind_m_s;
        log.push_str(&format!(
            "the weather: realm at 4 km, one world day spun up ({air_s:.0} s for {}); the box's air from its column at ({ax:.0}, {ay:.0}) ({:?}): {:.1} K at 10 m, {:.1} K at {:.0} m, wind ({:.2}, {:.2}) m/s east, north at 10 m; the site's own cell {:?}\n",
            if sc.twin { "it and its twin" } else { "it" },
            a.kind_at(ax, ay),
            a.air_at(ax, ay, 10.0).temp,
            a.air_at(ax, ay, sc.air_top_m).temp,
            sc.air_top_m,
            w[0],
            w[1],
            a.kind_at(cx, vent_y)
        ));
        cy.air = Some(a);
    }
    log.push_str(&format!(
        "LIVE CYCLE, seed 22: the island's coast at column {ci} ({:?})\nlava: the island's own ({} primary; MgO {:.2} wt%, vent {:.0} C by its MgO, GRD log10 eta {:.2} Pa s melt, apparent {:.0} Pa s; in GRD's calibrated range: {}); its tube (step {}): {:.2} m3/s on {:.1} deg, {:.1} km long, cooling {:.2} C/km: delivered at {t_c:.0} C; flow here {q:.2} m3/s ({:.0} kg/s, melt density {:.0}); set rock {} ({:.0} kg/m3)\n",
        mk.strata.cols[ci as usize].at,
        led.primary,
        lava.mgo_wt,
        lava.t_c,
        lava.log10_eta_melt,
        lava.eta_app_pa_s,
        lava.in_range,
        row.step,
        row.tube.q_m3_s,
        row.tube.slope_deg,
        row.tube.length_m / 1000.0,
        formed.cooling_c_km,
        kg_s,
        cy.w.l.melt.density,
        comp.as_ref().map_or("none".to_string(), |c| c.name.clone()),
        solid_rho
    ));
    log.push_str(&format!("the sea's salt: {:.2} g per kg of its water ({:.1} t in the region's sea), laid as crust past {} x (halite)\n", cy.sea_salt_mg_g, salted as f64 / 1e9, crate::world::cycle::HALITE_CF));
    log.push_str(&format!(
        "site: shore at y {shore_y:.0}, vent at ({:.0}, {:.0}, {:.1}) (ground {vent_g:.1} m, {} m inland); region {:?} of {h} m at ({x0}, {y0}, {z0}); ground {gmin:.1} to {gmax:.1} m; the box's air {:?} cells of {} m to {:.0} m; ground water {:.1} t in {} columns, sea water in the pores {:.1} t; built in {:.0} s\n",
        vent[0],
        vent[1],
        vent[2],
        sc.inland_m,
        region.n,
        cy.w.l.gas.n,
        cy.w.l.gas.h,
        z0 + cy.w.l.gas.n[2] as f64 * cy.w.l.gas.h,
        cy.w.gr.total_g() as f64 / 1e6,
        cy.w.gr.book.columns().len(),
        cy.w.gr.static_g as f64 / 1e6,
        wall.elapsed().as_secs_f64()
    ));
    Site { cy, ground0, vent, shore_y, t_k, q_m3_s: q, water_t0, log }
}

/// The share of a sea-water crust's magnesium chloride that hydrolyses to HCl (`Opts::hcl_share`): Edmonds & Gerlach 2006's maximum, all of it
/// where sea water boils dry (`source notes: cycle-entry-steam.md` 1). The measured plumes' HCl/H2O (their 3.3e-4 mean) then tests how much
/// of the steam the sim boils to dryness.
fn hcl_share() -> f64 {
    1.0
}

/// The cycle's lines at a moment (measures, heat, plume, books).
fn report(st: &Site) -> String {
    let cy = &st.cy;
    let m = cy.measure(&st.ground0);
    let ht = cy.heat(st.water_t0);
    let p = cy.plume();
    let b = cy.w.books();
    let mut o = format!(
        "t {:5.0} s: lava in {:.1} t (liquid {:.1} t, set {:.1} t: crystalline {:.1}, glassy crust {:.1}, hyaloclastite {:.1}, pillow {:.1}); steam made {:.2} t (in dry cells {:.2} t), out of the water {:.2} t; box air: vapour {:+.1} kg, mist {:.1} kg; mist back {:.1} kg; plume rain {:.1} kg on the region, {:.1} kg beyond; escaped {:.1} kg, to the weather {:.1} kg; rain fell {:.1} kg (pores {:.1}, liquid {:.1}; the weather's {:.1} kg); ground to liquid {:+.1} kg; crust {} mol (Na {} Cl {}), HCl {} mol; new land {:.0} m2, sea floor covered {:.0} m2; wire books {}\n",
        m.time_s, m.lava_in_kg / 1e3, m.lava_liquid_kg / 1e3, m.lava_set_kg / 1e3, m.set_kg[0] / 1e3, m.set_kg[1] / 1e3, m.set_kg[2] / 1e3, m.set_kg[3] / 1e3,
        m.steam_made_kg / 1e3, cy.books.steam_dry_g as f64 / 1e6, m.steam_out_kg / 1e3, m.air_vapour_kg, m.air_mist_kg, m.mist_back_kg, m.plume_rain_region_kg, m.plume_rain_beyond_kg,
        m.escaped_kg, m.to_weather_kg, m.rain_fallen_kg, m.rain_soaked_kg, m.rain_liquid_kg, m.weather_rain_kg, m.ground_to_liquid_kg, m.crust_total_mol, m.crust_na_mol, m.crust_cl_mol, m.hcl_mol,
        m.new_land_m2, m.sea_floor_covered_m2, if b.check().is_ok() { "exact".to_string() } else { format!("OFF: {:?}", b.check()) }
    );
    let led = cy.w.l.ledger;
    let (salt_d, salt_c) = cy.w.l.salt_total_mg();
    o.push_str(&format!(
        "        steam by path: made {:.2} t = out {:.2} t + recondensed in the water over it {:.2} t + trapped {:.3} t (vented through the lava's rock {:.2} t); set cells: water pushed out {:.2} t, stuck {}, full set cells open {}; salt: in {:.1} kg = dissolved {:.1} + crust {:.2} + out {:.2} kg (crust laid {:.2} kg, dissolved again {:.2} kg)\n",
        led.made_g as f64 / 1e6, led.boiled_g as f64 / 1e6, led.recondensed_g as f64 / 1e6, led.trapped_g as f64 / 1e6, led.vented_g as f64 / 1e6, led.set_displaced_g as f64 / 1e6, led.set_stuck, cy.w.l.full_set_open(),
        led.salt_in_mg as f64 / 1e6, salt_d as f64 / 1e6, salt_c as f64 / 1e6, led.salt_out_mg as f64 / 1e6, cy.books.crust_laid_mg as f64 / 1e6, cy.books.crust_back_mg as f64 / 1e6
    ));
    o.push_str(&format!(
        "        heat: in {:.3e} J; lava now {:.3e}, set {:.3e}, radiated {:.3e}, to the air {:.3e}, to the rock {:.3e}, to the water {:.3e} (latent {:.3e}, the water's warmth {:.3e}); residual {:.3e} ({:.2e} of in); plume: top of mist {:.0} m, of water {:.0} m, centroid {:.0} m\n",
        ht.lava_in_j, ht.lava_now_j, ht.lava_set_j, ht.radiated_j, ht.convected_j, ht.ground_j, ht.to_water_j, ht.latent_j, ht.water_sensible_j, ht.residual_j, ht.residual_j / ht.lava_in_j.max(1.0), p.top_mist_m, p.top_water_m, p.centroid_m
    ));
    // LIVE CYCLE v2: the shore, and lava at the region's walls
    let sh = &cy.shore;
    let l = &cy.w.l;
    let [nx, ny, nz] = l.region.n;
    let mut edge_g = 0i64;
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                if i == 0 || j == 0 || i + 1 == nx || j + 1 == ny {
                    edge_g += l.grams(i, j, k).1;
                }
            }
        }
    }
    let made_edge = l.made.keys().filter(|&&c| {
        let (i, j) = (c % nx, (c / nx) % ny);
        i == 0 || j == 0 || i + 1 == nx || j + 1 == ny
    });
    o.push_str(&format!(
        "        shore: loose rock fell {} cells, slid {}, coherent rock broke off {} (refused {}; its tensile strength {:.3e} Pa); water sealed against lava {} cells (most {}); fallen blocks pushed {:.2} t of water aside; at the walls: liquid lava {:.1} t, rock cells made {}\n",
        sh.loose_fell, sh.loose_slid, sh.coherent_fell, sh.refused, sh.sigma_t_pa.unwrap_or(f64::NAN), sh.sealed_now, sh.sealed_max, l.ledger.fallen_displaced_g as f64 / 1e6, edge_g as f64 / 1e6, made_edge.count()
    ));
    // LIVE CYCLE v3: the clasts, the inflation, the bursts, the spray, the delta's thickness and the lens
    let led = l.ledger;
    let (dn, dmean, dmax, dabove) = delta_thickness(st);
    let (ln, lfresh, lhead, lg) = lens(st);
    let bmax = sh.bursts.iter().map(|b| b.2).fold(0.0, f64::max);
    let bsteam: i64 = sh.bursts.iter().map(|b| b.4).sum();
    let (bwork, bkg) = sh.bursts.iter().fold((0.0, 0.0), |a, b| (a.0 + b.5, a.1 + b.7));
    let (gs, _) = cy.w.gr.salt_books();
    o.push_str(&format!(
        "        v3: clasts broken off {:.1} t ({:.1}% of lava in; in rock {:.1} t), hyaloclastite cells {} of {} made; fronts held {} face-steps, crusts lifted {}; delta over new land: {dn} columns, {dmean:.2} m thick on average (most {dmax:.1} m), {dabove:.2} m over the sea; sealed against lava on {} ticks, bursts {} (most overpressure {:.3e} Pa, steam {:.1} kg, work {:.3e} J over {:.1} t of roof: {:.3} kJ/kg); spray {:.1} t ({:.2} per steam out); ground water's salt {:.2} kg; lens: {ln} columns under new land hold {:.1} t, fresh share {:.3}, head over the sea {:.3} m (Ghyben-Herzberg 40x: {:.2} m); digest {:016x}\n",
        led.granulated_g as f64 / 1e6,
        100.0 * led.granulated_g as f64 / led.lava_in_g.max(1) as f64,
        led.gran_rock_g as f64 / 1e6,
        l.made.values().filter(|&&s| s == crate::world::liquid::Set::Hyaloclastite).count(),
        l.made.len(),
        led.fronts_held,
        led.crusts_lifted,
        sh.sealed_ticks,
        sh.bursts.len(),
        bmax,
        bsteam as f64 / 1000.0,
        bwork,
        bkg / 1000.0,
        if bkg > 0.0 { bwork / bkg / 1000.0 } else { 0.0 },
        led.spray_g as f64 / 1e6,
        led.spray_g as f64 / led.boiled_g.max(1) as f64,
        gs as f64 / 1e6,
        lg / 1e6,
        lfresh,
        lhead,
        40.0 * lhead,
        cy.digest()
    ));
    o
}

/// LIVE CYCLE v3: the delta's thickness over its new land: in each column the ground was under the sea and the lava's surface (liquid or set,
/// rock it made whole) is now over it, the surface less the ground there at the start (the old sea floor). Columns, mean and most (m), and the
/// mean height over the sea.
fn delta_thickness(st: &Site) -> (usize, f64, f64, f64) {
    let l = &st.cy.w.l;
    let r = l.region;
    let [nx, ny, nz] = r.n;
    let (mut n, mut sum, mut most, mut above) = (0usize, 0.0, 0.0f64, 0.0);
    for j in 0..ny {
        for i in 0..nx {
            let g0 = st.ground0[j * nx + i];
            if g0 >= 0.0 {
                continue;
            }
            let mut top: Option<f64> = None;
            for k in 0..nz {
                let idx = (k * ny + j) * nx + i;
                let fill = if l.made.contains_key(&idx) {
                    1.0
                } else {
                    let (_, fl, ff) = l.fills(i, j, k);
                    fl + ff
                };
                if fill > 1.0e-3 {
                    top = Some(r.z0 + (k as f64 + fill.min(1.0)) * r.h);
                }
            }
            if let Some(t) = top.filter(|&t| t > 0.0) {
                n += 1;
                sum += t - g0;
                most = most.max(t - g0);
                above += t;
            }
        }
    }
    if n == 0 {
        return (0, 0.0, 0.0, 0.0);
    }
    (n, sum / n as f64, most, above / n as f64)
}

/// LIVE CYCLE v3: the ground water under the new land (`Ground::salt_on`): the columns holding rock the lava made with water in their store, their
/// grams, the fresh share of it by its salt (1 - its salt per gram over the sea's), grams-weighted, and the mean of their tables over the sea (m).
fn lens(st: &Site) -> (usize, f64, f64, f64) {
    let l = &st.cy.w.l;
    let [nx, ny, nz] = l.region.n;
    let made: Vec<bool> = (0..nx * ny).map(|c| (0..nz).any(|k| l.made.contains_key(&(k * ny * nx + c)))).collect();
    lens_over(st, &made)
}

/// The ground water of the columns `mask` picks: (columns with water, fresh share, mean head m, grams).
fn lens_over(st: &Site, mask: &[bool]) -> (usize, f64, f64, f64) {
    let cy = &st.cy;
    let l = &cy.w.l;
    let gr = &cy.w.gr;
    let [nx, ny, _] = l.region.n;
    let (mut n, mut g_all, mut fresh_g, mut head) = (0usize, 0.0, 0.0, 0.0);
    for j in 0..ny {
        for i in 0..nx {
            let c = j * nx + i;
            if !mask[c] {
                continue;
            }
            let (g, mg) = gr.column_salt(c);
            if g <= 0 {
                continue;
            }
            n += 1;
            let f = 1.0 - (mg as f64 / g as f64) / cy.sea_salt_mg_g.max(1.0e-9);
            g_all += g as f64;
            fresh_g += g as f64 * f;
            head += gr.head(c).unwrap_or(0.0);
        }
    }
    if n == 0 {
        return (0, 0.0, 0.0, 0.0);
    }
    (n, fresh_g / g_all, head / n as f64, g_all)
}

/// Smoke: a small site, a minute, its lines (prints).
#[test]
#[ignore]
fn probe_cycle_smoke() {
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
    let sc = SiteCfg { h: env("CY_H", 2.0), nx: env("CY_NX", 64.0) as usize, ny: env("CY_NY", 64.0) as usize, q_m3_s: None, air: env("CY_AIR", 1.0) > 0.0, twin: false, air_top_m: env("CY_TOP", 400.0), chunk_s: env("CY_CHUNK", 0.25), inland_m: env("CY_INLAND", 8.0), gas_m: env("CY_GAS", 8.0), south_m: env("CY_SOUTH", 16.0), gas_pad: env("CY_PAD", 0.0) as usize, open_sides: env("CY_OPEN", 0.0) > 0.0, coast_pores: env("CY_PORES", 0.0) > 0.0, film_boil: env("CY_FILM", 1.0) > 0.0, shore: env("CY_SHORE", 1.0) > 0.0, v3: V3::from_env(), v4: V4::from_env() };
    let mut st = site(sc);
    eprint!("{}", st.log);
    let secs = env("CY_S", 60.0) as usize;
    let t0 = std::time::Instant::now();
    let mut aw = (0u64, 0u64);
    for s in 0..secs {
        st.cy.tick(1.0);
        if s % 10 == 9 {
            if std::env::var("CY_AWAKE").is_ok() {
                // LIVE CYCLE v4 diagnostic: the bricks awake (cumulative mean a sub-step) and the transfer's share
                let l = &st.cy.w.l;
                let ss = (10.0 / l.max_step()).max(1.0);
                eprintln!("t {}: bricks live {:.0} awake {:.0} (the last 10 s, a sub-step); transfer {:.1} s fluxes {:.1} s", s + 1, (l.bricks_live - aw.0) as f64 / ss, (l.bricks_awake - aw.1) as f64 / ss, l.pass_ns[3] as f64 * 1e-9, l.pass_ns[2] as f64 * 1e-9);
                aw = (l.bricks_live, l.bricks_awake);
            } else {
                eprint!("{}", report(&st));
            }
        }
        if s % 60 == 59 {
            snap(&st, &format!("smoke-{:04}.png", s + 1), &format!("SMOKE T {} S", s + 1));
        }
    }
    let (gms, lms, rms) = st.cy.w.costs.per_tick_ms();
    eprintln!(
        "wall {:.1} s for {secs} s; costs wire {:.1} (per tick: ground {gms:.0} ms, liquid {lms:.0} ms, chemistry {rms:.0} ms) salts {:.2} rain {:.2} weather {:.1}; the air's heat pieces {}; digest {:016x}",
        t0.elapsed().as_secs_f64(), st.cy.cost_s[0], st.cy.cost_s[1], st.cy.cost_s[2], st.cy.cost_s[3], st.cy.w.l.gas.heat_pieces, st.cy.digest()
    );
    // LIVE CYCLE v4: the liquid's passes (s) and its bricks (mean live, mean awake per sub-step)
    let l = &st.cy.w.l;
    let ss = (l.time / l.max_step()).max(1.0);
    eprintln!(
        "liquid passes, s: tend {:.1}, potentials {:.1}, fluxes+limit {:.1}, transfer {:.1}, heat {:.1}, drain+v4 {:.1}; bricks live {:.0}, awake {:.0} a sub-step (of {} in the region)",
        l.pass_ns[0] as f64 * 1e-9, l.pass_ns[1] as f64 * 1e-9, l.pass_ns[2] as f64 * 1e-9, l.pass_ns[3] as f64 * 1e-9, l.pass_ns[4] as f64 * 1e-9, l.pass_ns[5] as f64 * 1e-9,
        l.bricks_live as f64 / ss, l.bricks_awake as f64 / ss, l.region.n.iter().map(|n| n.div_ceil(8)).product::<usize>()
    );
    let _ = (st.vent, st.shore_y, st.t_k, st.q_m3_s, OUT.as_str());
}

/// The materials and the makeup's water down the vent's column and a sea column (prints).
#[test]
#[ignore]
fn probe_site_water() {
    let mk = mk22();
    let vox = voxels22();
    for (x, y) in [(180_500.0, 36_350.0), (180_500.0, 36_330.0), (180_500.0, 36_290.0)] {
        let col = vox.column(x, y, true);
        eprintln!("column ({x}, {y}) ground {:.1}", col.ground);
        let mut z = col.ground + 1.0;
        while z > col.ground - 30.0 {
            let m = vox.mat_in(&col, z);
            let w = mk.water_in(&vox, x, y, &col, z);
            eprintln!("  z {z:6.1} mat {m:3} sat {:.2} table depth {:.1} interface {:.1} phi {:.3} k {:.2e}", w.saturation, w.table_depth_m, w.interface_depth_m, w.porosity, w.permeability_m2);
            z -= 2.0;
        }
    }
}

/// A diagnostic picture of the site (PNG, `OUT/name`): left, the map from above (ground shaded by height; sea water by its depth, blue; liquid lava
/// by its thickness, orange to yellow; rock the lava made, grey-brown; the vent, a white cross); middle, the north-south section through the vent
/// (rock grey, made rock brown, water blue, lava by temperature); right, the box's air in the same section (excess vapour green, mist white-grey,
/// its warmth over the layer's red), to its top. Labels at the top.
fn snap(st: &Site, name: &str, title: &str) {
    use crate::world::react::png::{text, Img};
    let l = &st.cy.w.l;
    let r = l.region;
    let [nx, ny, nz] = r.n;
    let sc = 4usize;
    let g = &l.gas;
    let (gx, gy, gz) = (g.n[0], g.n[1], g.n[2]);
    let air_px = 2usize;
    let w = nx * sc + 10 + ny * sc + 10 + gy * sc * g.r / 2;
    let hh = (ny * sc).max(nz * sc).max(gz * air_px) + 40;
    let mut img = Img::new(w, hh, [24, 26, 32]);
    text(&mut img, 4, 4, 2, [200, 200, 190], title);
    let y_top = 30;
    // map: north (small y) at the top
    for j in 0..ny {
        for i in 0..nx {
            let mut c = {
                let gr = st.ground0[j * nx + i];
                let f = ((gr + 10.0) / 30.0).clamp(0.0, 1.0);
                [(60.0 + 70.0 * f) as u8, (58.0 + 60.0 * f) as u8, (50.0 + 40.0 * f) as u8]
            };
            let (mut wg, mut lg, mut made, mut tl_max) = (0i64, 0i64, 0usize, 0.0f64);
            for k in 0..nz {
                let (a, b) = l.grams(i, j, k);
                wg += a;
                lg += b;
                if b > 0 {
                    tl_max = tl_max.max(l.cell_heat(i, j, k).1);
                }
                let idx = (k * ny + j) * nx + i;
                if l.made.contains_key(&idx) || l.frozen_g(i, j, k) > 0 {
                    made += 1;
                }
            }
            if wg > 0 {
                let d = wg as f64 / 1000.0 / (l.amb.water_density * r.h * r.h);
                let f = (d / 6.0).clamp(0.0, 1.0);
                c = [(40.0 - 20.0 * f) as u8, (90.0 - 40.0 * f) as u8, (150.0 + 30.0 * f) as u8];
            }
            if made > 0 {
                c = [120, 100, 85];
            }
            if lg > 0 {
                let d = lg as f64 / 1000.0 / (l.melt.density * r.h * r.h);
                let f = ((tl_max - 900.0) / 500.0).clamp(0.0, 1.0);
                let a = (d / 2.0).clamp(0.3, 1.0);
                c = [(c[0] as f64 * (1.0 - a) + a * (200.0 + 35.0 * f)) as u8, (c[1] as f64 * (1.0 - a) + a * (60.0 + 140.0 * f)) as u8, (c[2] as f64 * (1.0 - a) + a * (30.0 + 60.0 * f)) as u8];
            }
            fill(&mut img, i * sc, y_top + j * sc, sc, sc, c);
        }
    }
    let (vi, vj) = (((st.vent[0] - r.x0) / r.h) as usize, ((st.vent[1] - r.y0) / r.h) as usize);
    for d in 0..sc * 3 {
        img.set((vi * sc + d).saturating_sub(sc), y_top + vj * sc, [230, 230, 220]);
        img.set(vi * sc, (y_top + vj * sc + d).saturating_sub(sc), [230, 230, 220]);
    }
    // section through the vent's x: y across, z up
    let x1 = nx * sc + 10;
    for k in 0..nz {
        for j in 0..ny {
            let idx = (k * ny + j) * nx + vi;
            let (a, b) = l.grams(vi, j, k);
            let mut c = [30, 32, 40];
            if l.solid[idx] != 0 {
                c = if l.made.contains_key(&idx) { [130, 100, 80] } else { [90, 90, 88] };
            }
            if l.frozen_g(vi, j, k) > 0 {
                c = [130, 100, 80];
            }
            if a > 0 {
                let tw = l.cell_heat(vi, j, k).0;
                let f = ((tw - 290.0) / 80.0).clamp(0.0, 1.0);
                c = [(40.0 + 150.0 * f) as u8, (90.0 - 20.0 * f) as u8, (170.0 - 100.0 * f) as u8];
            }
            if b > 0 {
                let tl = l.cell_heat(vi, j, k).1;
                let f = ((tl - 900.0) / 500.0).clamp(0.0, 1.0);
                c = [(170.0 + 65.0 * f) as u8, (50.0 + 160.0 * f) as u8, (30.0 + 80.0 * f) as u8];
            }
            fill(&mut img, x1 + j * sc, y_top + (nz - 1 - k) * sc, sc, sc, c);
        }
    }
    // the box's air through the vent's gas column
    let x2 = x1 + ny * sc + 10;
    let gi = g.pad + vi / g.r;
    let px = sc * g.r / 2;
    let prof = g.amb_t.clone().unwrap_or_else(|| vec![g.t_amb; gz]);
    let vol = g.h * g.h * g.h;
    for gk in 0..gz {
        for gj in 0..gy {
            let c0 = (gk * gy + gj) * gx + gi;
            let mut c = [28, 30, 38];
            if g.open[c0] == 0 {
                c = [70, 70, 68];
            } else {
                let dt = f64::from(g.t[c0] - prof[gk]);
                let v = g.vap[c0] as f64 * 1.0e-6 / vol * 1000.0; // g/m3
                let m = g.mist[c0] as f64 * 1.0e-6 / vol * 1000.0;
                let fv = (v / 2.0).clamp(-1.0, 1.0);
                let fm = (m / 2.0).clamp(0.0, 1.0);
                let ft = (dt / 5.0).clamp(0.0, 1.0);
                c = [(28.0 + 150.0 * ft + 150.0 * fm) as u8, (30.0 + 120.0 * fv.max(0.0) + 150.0 * fm) as u8, (38.0 + 140.0 * fm + 60.0 * (-fv).max(0.0)) as u8];
            }
            fill(&mut img, x2 + gj * px, y_top + (gz - 1 - gk) * air_px, px, air_px, c);
        }
    }
    let _ = std::fs::create_dir_all(&*OUT);
    img.save(std::path::Path::new(&format!("{}/{name}", OUT.as_str()))).expect("saved");
}

fn fill(img: &mut crate::world::react::png::Img, x: usize, y: usize, w: usize, h: usize, c: [u8; 3]) {
    for yy in 0..h {
        for xx in 0..w {
            img.set(x + xx, y + yy, c);
        }
    }
}

fn small(air_top_m: f64) -> SiteCfg {
    SiteCfg { h: 2.0, nx: 48, ny: 40, q_m3_s: None, air: true, twin: false, air_top_m, chunk_s: 0.25, inland_m: 2.0, gas_m: 8.0, south_m: 16.0, gas_pad: 2, open_sides: true, coast_pores: true, film_boil: true, shore: true, v3: V3::default(), v4: V4::default() }
}

/// LIVE CYCLE: a short coupled cycle at the island's coast keeps every book, every tick: the wire's (liquid, ground, chemistry: `Books::check`),
/// and the cycle's crossings: the plume's rain taken out of the liquid's air is the rain landed on the region and beyond it; the rain handed to
/// the region is what the ground says fell (to its sub-gram carry per column); the vapour handed to the weather is what its `from_below` received;
/// the weather's rain taken for the region is what its bucket's drain booked; the HCl sent is what the chemistry's air holds; the salts laid are
/// what left the bodies (the chemistry's total, in `check`).
#[test]
fn a_live_cycle_keeps_every_book_each_tick() {
    let mut st = site(small(240.0));
    eprint!("{}", st.log);
    let cy = &mut st.cy;
    let a0 = cy.air.as_ref().unwrap().acc.clone();
    let cl0 = cy.w.r.ledger.air[crate::world::matter::El::Cl as usize];
    let out0 = cy.w.l.ledger.water_out_g;
    for s in 0..240 {
        cy.tick(1.0);
        if let Err(e) = cy.w.books().check() {
            panic!("tick {s}: {e}");
        }
        assert_eq!(cy.lava_book(), 0, "tick {s}: the lava's grams");
        // LIVE CYCLE v2: the steam by path, the salt, the full set cells
        let led = cy.w.l.ledger;
        assert_eq!(led.made_g, led.boiled_g + led.recondensed_g + led.trapped_g, "tick {s}: every gram boiled went out, recondensed or was trapped");
        assert_eq!(led.made_g, cy.books.steam_made_g, "tick {s}: the boil log is the liquid's");
        let (sd, sc) = cy.w.l.salt_total_mg();
        assert_eq!(led.salt_in_mg, sd + sc + led.salt_out_mg, "tick {s}: the salt's mg");
        assert_eq!(cy.books.crust_laid_mg - cy.books.crust_back_mg, sc, "tick {s}: the crust the chemistry holds is the liquid's");
        assert_eq!(cy.w.l.full_set_open(), 0, "tick {s}: a full set cell left open");
        // LIVE CYCLE v2: the shore acts. At 60 s two blocks of the lava's rock are put in the air over open sea far from the lava (a loose
        // one, hyaloclastite, and a coherent one, crystalline, both hanging free): the next tick's `shore_settle` drops them into the sea, the
        // water they land in pushed aside, every book still closing
        if s == 60 {
            let l = &mut cy.w.l;
            let [nx, ny, nz] = l.region.n;
            let mut put = Vec::new();
            'find: for j in 1..ny / 3 {
                for i in (2..nx - 2).step_by(6) {
                    for k in 0..nz - 1 {
                        let open = |l: &crate::world::liquid::Liquids, kk: usize| l.solid[l.cell(i, j, kk)] == 0;
                        let (w, lv) = l.grams(i, j, k);
                        let (w1, lv1) = l.grams(i, j, k + 1);
                        if open(l, k) && open(l, k + 1) && w > 0 && lv == 0 && w1 == 0 && lv1 == 0 && l.frozen_g(i, j, k) == 0 {
                            put.push([i, j, k + 1]);
                            if put.len() == 2 {
                                break 'find;
                            }
                            break;
                        }
                    }
                }
            }
            assert_eq!(put.len(), 2, "two places over open sea");
            assert!(l.place_rock(put[0][0], put[0][1], put[0][2], crate::world::liquid::Set::Hyaloclastite));
            assert!(l.place_rock(put[1][0], put[1][1], put[1][2], crate::world::liquid::Set::Crystalline));
            let (lf, cf) = (cy.shore.loose_fell, cy.shore.coherent_fell);
            let disp = cy.w.l.ledger.fallen_displaced_g;
            cy.tick(1.0);
            assert!(cy.w.books().check().is_ok(), "the books after the fall");
            assert_eq!(cy.lava_book(), 0, "the lava's grams after the fall");
            assert!(cy.shore.loose_fell > lf, "the loose block fell");
            assert!(cy.shore.coherent_fell > cf, "the hanging coherent block broke off");
            assert!(cy.w.l.ledger.fallen_displaced_g > disp, "the water they fell into was pushed aside");
            eprintln!("shore: blocks put at {put:?}; fell {:?}; pushed aside {} g", cy.shore.events, cy.w.l.ledger.fallen_displaced_g - disp);
        }
        // half-way: a cloud over the region, 3 kg of mist in each of 32 cells (6 g/m3, five times the warm-rain threshold; booked into the liquid
        // as water from outside), to rain through the plume's law
        if s == 120 {
            let g = &mut cy.w.l.gas;
            let (gx, gy) = (g.n[0], g.n[1]);
            for k in 12..14 {
                for j in gy / 2 - 2..gy / 2 + 2 {
                    for i in gx / 2 - 2..gx / 2 + 2 {
                        g.mist[(k * gy + j) * gx + i] += 3_000_000;
                    }
                }
            }
            g.on = true;
            cy.w.l.ledger.water_in_g += 32 * 3_000;
        }
    }
    eprint!("{}", report(&st));
    let cy = &st.cy;
    let b = &cy.books;
    assert!(b.steam_made_g > 0, "the lava boiled the sea");
    assert!(b.plume_rain_g > 0, "the mist rained");
    assert_eq!(b.plume_rain_g, b.plume_rain_region_g + b.plume_rain_beyond_g, "the plume's rain landed on the region or beyond it");
    assert_eq!(b.rain_mist_drop_mg, 1000 * b.plume_rain_g, "the plume's rain is what the box's air lost as mist");
    assert!(cy.w.l.ledger.water_out_g - out0 >= b.plume_rain_g, "and it is booked out of the liquid");
    let fell = cy.w.gr.book.rain_fallen_g as f64;
    let cols = (cy.w.l.region.n[0] * cy.w.l.region.n[1]) as f64;
    // the plume's rain that landed in the last tick waits in the next tick's fall
    let pending: i64 = cy.fall.g_col.iter().sum();
    let owed = b.rain_handed_g + pending as f64 - b.plume_rain_region_g as f64 - b.air_rain_handed_g;
    eprintln!("rain handed {:.0} g (plume {} g, {pending} g of it still to fall; weather {:.1} g), the ground says fell {fell} g", b.rain_handed_g, b.plume_rain_region_g, b.air_rain_handed_g);
    assert!(owed.abs() < 1.0e-6 * b.rain_handed_g.max(1.0), "the handed rain is the plume's and the weather's");
    assert!((b.rain_handed_g - fell).abs() <= cols, "the ground got the rain handed: {} against {fell}", b.rain_handed_g);
    let a = cy.air.as_ref().unwrap();
    let got = a.acc.from_below - a0.from_below;
    let owed_mg: i64 = b.to_air_owed_mg.values().sum();
    eprintln!("to the weather {} mg (owed {owed_mg} mg; the wire handed {} mg), received {got:.6} kg; drained {:.6} kg, taken {:.6} kg", b.to_air_mg, cy.w.to_air_mg, a.acc.drain - a0.drain, b.air_rain_kg);
    assert!((got - b.to_air_mg as f64 * 1.0e-6).abs() <= 1.0e-9 * got.max(1.0), "the weather received what was handed");
    assert_eq!(b.to_air_mg + owed_mg, cy.w.to_air_mg, "every mg the box let go is handed or owed");
    if a.s.kind[*cy.air_cells.keys().next().unwrap()] == crate::world::atmos::Kind::Land {
        assert!(((a.acc.drain - a0.drain) - b.air_rain_kg).abs() <= 1.0e-9 * b.air_rain_kg.max(1.0), "the weather's drain is the rain taken");
    }
    assert_eq!(cy.w.r.ledger.air[crate::world::matter::El::Cl as usize] - cl0, i128::from(b.hcl_mol), "the HCl sent is in the air");
    assert!(cy.w.books().check().is_ok());
}

/// LIVE CYCLE: the coupled cycle (liquid, ground, chemistry, the box's air, the weather) run twice from the same start agrees to the bit.
#[test]
fn the_live_cycle_repeats_to_the_bit() {
    let run = || {
        let mut st = site(small(160.0));
        st.cy.hcl_v4(); // LIVE CYCLE v6: v4's HCl, so this test's digest stays its own version's
        for _ in 0..200 {
            st.cy.tick(1.0);
        }
        (st.cy.digest(), st.cy.books.steam_made_g)
    };
    let (a, sa) = run();
    let (b, sb) = run();
    eprintln!("digests {a:016x} {b:016x}; steam {sa} g, {sb} g");
    assert!(sa > 0, "the run boiled sea water");
    assert_eq!(a, b, "the same start, the same cycle");
}

/// LIVE CYCLE v3: every book of the cycle at a tick: the wire's (liquid water and its air, ground water, chemistry's elements: `Books::check`),
/// the lava's grams, the steam by path and the boil log, the liquid's salt and the chemistry's crust, the ground water's salt (`Ground::salt_on`),
/// the clasts the contact broke (`Liquids::granulated_now_g`: on the floors now + in rock = booked), the bursts' steam in the boil log.
fn v3_books(cy: &Cycle) -> Result<(), String> {
    cy.w.books().check()?;
    if cy.lava_book() != 0 {
        return Err(format!("the lava's grams off by {}", cy.lava_book()));
    }
    let led = cy.w.l.ledger;
    if led.made_g != led.boiled_g + led.recondensed_g + led.trapped_g {
        return Err(format!("steam made {} g against out {} + recondensed {} + trapped {}", led.made_g, led.boiled_g, led.recondensed_g, led.trapped_g));
    }
    if led.made_g != cy.books.steam_made_g {
        return Err(format!("steam made {} g against the boil log's {}", led.made_g, cy.books.steam_made_g));
    }
    let (sd, sc) = cy.w.l.salt_total_mg();
    if led.salt_in_mg != sd + sc + led.salt_out_mg {
        return Err(format!("the liquid's salt: in {} mg against dissolved {sd} + crust {sc} + out {}", led.salt_in_mg, led.salt_out_mg));
    }
    if cy.books.crust_laid_mg - cy.books.crust_back_mg != sc {
        return Err(format!("the chemistry's crust {} mg against the liquid's {sc}", cy.books.crust_laid_mg - cy.books.crust_back_mg));
    }
    let (gs, gb) = cy.w.gr.salt_books();
    if gs != gb || cy.w.gr.salt.iter().any(|&m| m < 0) {
        return Err(format!("the ground water's salt {gs} mg against its book's {gb}"));
    }
    let (on_floors, in_rock) = cy.w.l.granulated_now_g();
    if on_floors + in_rock != led.granulated_g {
        return Err(format!("the clasts: on the floors {on_floors} g + in rock {in_rock} against broken off {}", led.granulated_g));
    }
    Ok(())
}

fn small_v3(air_top_m: f64) -> SiteCfg {
    SiteCfg { v3: V3 { at: Some(STEEP_AT), no_sand: true, granulate: true, inflate: true, littoral: true, lens: true, spray: true, refill: true }, ..small(air_top_m) }
}

/// LIVE CYCLE v3: the cycle with every v3 switch on, at the steep coast with no beach, keeps every book each tick (`v3_books`).
#[test]
fn a_v3_cycle_keeps_every_book_each_tick() {
    let mut st = site(small_v3(240.0));
    eprint!("{}", st.log);
    let mut worst = 0.0f64;
    for s in 0..240 {
        st.cy.tick(1.0);
        if let Err(e) = v3_books(&st.cy) {
            panic!("tick {s}: {e}");
        }
        assert_eq!(st.cy.w.l.full_set_open(), 0, "tick {s}: a full set cell left open");
        // LIVE CYCLE v3 (`Liquids::heat_bounds`): the lava's heat book, every tick, to f64's rounding (5.8e-13 here; it was
        // 1.9e-7 before the temperature was solved for the stored crystal fraction and the sources mixed as enthalpy)
        let ht = st.cy.heat(st.water_t0);
        let r = ht.residual_j / ht.lava_in_j.max(1.0);
        worst = worst.max(r.abs());
        assert!(r.abs() < 1.0e-10, "tick {s}: the lava's heat book off by {r:.3e} of its heat in ({:.4e} J)", ht.residual_j);
    }
    eprintln!("the lava's heat book: worst {worst:.3e} of its heat in over 240 ticks");
    let led = st.cy.w.l.ledger;
    let (gs, _) = st.cy.w.gr.salt_books();
    eprintln!(
        "v3 small, 240 s: lava in {} t; broken off as clasts {} t ({} t in rock); fronts held {}, crusts lifted {}; sealed ticks {}, bursts {}; spray {} t; steam made {} t; ground salt {:.1} kg (in {:.1}, out {:.1}, far {:.1}, boiled {:.1})",
        led.lava_in_g as f64 / 1e6,
        led.granulated_g as f64 / 1e6,
        led.gran_rock_g as f64 / 1e6,
        led.fronts_held,
        led.crusts_lifted,
        st.cy.shore.sealed_ticks,
        st.cy.shore.bursts.len(),
        led.spray_g as f64 / 1e6,
        led.made_g as f64 / 1e6,
        gs as f64 / 1e6,
        st.cy.w.gr.salt_from_liquid_mg as f64 / 1e6,
        st.cy.w.gr.salt_to_liquid_mg as f64 / 1e6,
        st.cy.w.gr.salt_far_mg as f64 / 1e6,
        st.cy.w.gr.salt_boiled_mg as f64 / 1e6
    );
    {
        // where the clasts lie: cells holding set grams (not yet rock), with clasts, their fullest share, the stuck count
        let l = &st.cy.w.l;
        let [nx, ny, nz] = l.region.n;
        let (mut nf, mut ng, mut most, mut gsum) = (0usize, 0usize, 0.0f64, 0i64);
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let g = l.gran_at(i, j, k);
                    let f = l.fills(i, j, k).2;
                    if f > 0.0 {
                        nf += 1;
                        most = most.max(f);
                    }
                    if g > 0 {
                        ng += 1;
                        gsum += g;
                    }
                }
            }
        }
        eprintln!("  set floors in {nf} open cells (fullest {most:.3} of its cell), clasts in {ng} ({:.1} t); set stuck {}; rock cells made {}", gsum as f64 / 1e6, led.set_stuck, l.made.len());
    }
    assert!(led.granulated_g > 0, "the contact broke glass off");
    assert!(led.spray_g > 0, "the steam lifted spray");
}

fn small_v4(air_top_m: f64) -> SiteCfg {
    SiteCfg { v4: V4::all(), ..small_v3(air_top_m) }
}

/// LIVE CYCLE v4: the hottest water (C) over its boil at the weight of the water over it, in cells whose steam has a way out, and its grams
/// (`Liquids::superheat`).
fn superheat(st: &Site) -> (f64, i64, usize) {
    st.cy.w.l.superheat()
}

/// LIVE CYCLE v4: the cycle with every v3 and v4 switch on, at the steep coast with no beach, keeps every book each tick (`v3_books`), its
/// lava's heat book to 1e-10, and no water stays over its boil where its steam can leave (`Liquids::flash`).
#[test]
fn a_v4_cycle_keeps_every_book_each_tick() {
    let mut st = site(small_v4(240.0));
    let mut worst = 0.0f64;
    let mut hot = (0.0f64, 0i64, 0usize);
    for s in 0..240 {
        st.cy.tick(1.0);
        if let Err(e) = v3_books(&st.cy) {
            panic!("tick {s}: {e}");
        }
        assert_eq!(st.cy.w.l.full_set_open(), 0, "tick {s}: a full set cell left open");
        let ht = st.cy.heat(st.water_t0);
        let r = ht.residual_j / ht.lava_in_j.max(1.0);
        worst = worst.max(r.abs());
        assert!(r.abs() < 1.0e-10, "tick {s}: the lava's heat book off by {r:.3e} of its heat in ({:.4e} J)", ht.residual_j);
        let sh = superheat(&st);
        if sh.0 > hot.0 {
            hot = sh;
        }
    }
    let led = st.cy.w.l.ledger;
    let sh = &st.cy.shore;
    eprintln!(
        "v4 small, 240 s: heat book worst {worst:.3e}; lava in {} t; clasts {} t; flashed {} t; steam made {} t; superheat at a tick's end: worst {:.3} K over the boil ({} g, {} cells); benches {} (least FS {:.3}, wedges {}), explosions {}",
        led.lava_in_g as f64 / 1e6,
        led.granulated_g as f64 / 1e6,
        led.flashed_g as f64 / 1e6,
        led.made_g as f64 / 1e6,
        hot.0,
        hot.1,
        hot.2,
        sh.benches.len(),
        sh.fs_min,
        sh.wedges,
        sh.explosions.len()
    );
    for b in sh.benches.iter().take(8) {
        eprintln!("  bench {:?}", b);
    }
    assert!(led.flashed_g > 0, "water flashed");
    // (the flash runs in each of the liquid's steps; what the tick does after its last step, the ground's exchange and the shore's moves, can
    // leave a cell over: 0.102 K at most here before the pores' steam condensed only to the flash's boil (`heat::ground_steam`), 0.000 K
    // since, against v3's 674 C films; judgment: half a kelvin)
    assert!(hot.0 < 0.5, "water left {:.3} K over its boil where its steam could leave", hot.0);
}

/// LIVE CYCLE v4: the hottest water over its boil at each tick's end, in the small cycle with v3's switches (`CY_FLASH=1`: and the flash).
/// Asserts nothing.
#[test]
#[ignore]
fn probe_superheat() {
    // (`CY_V4=1`: every v4 switch; `CY_H`: the cell, m, over a 48 m square; `CY_S`: ticks)
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse::<f64>().ok()).unwrap_or(d);
    let flash = env("CY_FLASH", 0.0) > 0.0;
    let v4 = if env("CY_V4", 0.0) > 0.0 { V4::all() } else { V4 { flash, ..V4::default() } };
    let h = env("CY_H", 2.0);
    let n = (48.0 / h).round() as usize;
    let cfg = if h == 2.0 { SiteCfg { v4, ..small_v3(240.0) } } else { SiteCfg { v4, h, nx: n, ny: n, south_m: 8.0, ..small_v3(240.0) } };
    let mut st = site(cfg);
    st.cy.w.l.sh_probe = Some(Vec::new());
    let mut hot = (0.0f64, 0i64, 0usize, 0usize);
    for s in 0..env("CY_S", 240.0) as usize {
        st.cy.tick(1.0);
        let steps = st.cy.w.l.sh_probe.replace(Vec::new()).unwrap_or_default();
        let (a, b) = steps.iter().fold((0.0f64, 0.0f64), |m, x| (m.0.max(x.0), m.1.max(x.1)));
        let sh = superheat(&st);
        if sh.0 > 1.0 {
            eprintln!("tick {s}: the most over its boil after the liquid's sub-steps {a:.2} K, after its air's step {b:.2} K, at the tick's end {:.2} K", sh.0);
        }
        if sh.0 > hot.0 {
            hot = (sh.0, sh.1, sh.2, s);
        }
        if sh.0 > 1.0 {
            eprintln!("tick {s}: {:.2} K over ({} g in {} cells): the worst (cell, g, T K, its boil K, water over it m, lava round it g) {:?}", sh.0, sh.1, sh.2, st.cy.w.l.superheat_worst());
        }
        if s % 40 == 39 {
            eprintln!("tick {s}: now {:.2} K over ({} g in {} cells); worst so far {:.2} K at tick {}", sh.0, sh.1, sh.2, hot.0, hot.3);
        }
    }
}

/// LIVE CYCLE v4: the v4 cycle repeats to the bit.
#[test]
fn the_v4_cycle_repeats_to_the_bit() {
    let run = || {
        let mut st = site(small_v4(160.0));
        st.cy.hcl_v4(); // LIVE CYCLE v6: v4's HCl, so this test's digest stays its own version's
        for _ in 0..200 {
            st.cy.tick(1.0);
        }
        (st.cy.digest(), st.cy.books.steam_made_g, st.cy.w.l.ledger, st.cy.shore.benches.len())
    };
    let (a, sa, la, ba) = run();
    let (b, sb, lb, bb) = run();
    eprintln!("v4 digests {a:016x} {b:016x}; steam {sa} g, {sb} g; benches {ba} {bb}");
    assert!(sa > 0, "the run boiled sea water");
    assert_eq!(a, b, "the same start, the same cycle");
    assert_eq!(la, lb, "the same ledger");
}

/// LIVE CYCLE v6: the v5 cycle (v4's switches on, the HCl as v5 made it the default: `hcl_steam` on, `hcl_eq_k` 373.15 K) run twice from the same start agrees to the bit.
/// The digest is the cycle's v5-default digest (the same on aarch64: `main5a`'s 266509c33952daf5 is the 2 h run's).
#[test]
fn the_v5_default_cycle_repeats_to_the_bit() {
    let run = || {
        let mut st = site(small_v4(160.0));
        assert!(st.cy.hcl_steam && st.cy.hcl_eq_k == crate::world::cycle::HCL_EQ_K, "v5's HCl is the default");
        for _ in 0..200 {
            st.cy.tick(1.0);
        }
        (st.cy.digest(), st.cy.books.steam_made_g, st.cy.w.l.ledger, st.cy.shore.benches.len())
    };
    let (a, sa, la, ba) = run();
    let (b, sb, lb, bb) = run();
    eprintln!("v5 default digests {a:016x} {b:016x}; steam {sa} g, {sb} g; benches {ba} {bb}");
    assert!(sa > 0, "the run boiled sea water");
    assert_eq!(a, b, "the same start, the same cycle");
    assert_eq!(la, lb, "the same ledger");
}

/// LIVE CYCLE v3: rain on the land only (kg/m2/s), where the region's column tops out in rock over the sea's level (read once).
struct LandRain {
    x0: f64,
    y0: f64,
    h: f64,
    nx: usize,
    land: Vec<bool>,
    rate: f64,
}

impl crate::world::liquid::ground::RainIn for LandRain {
    fn water_kg_m2_s(&self, x: f64, y: f64) -> f64 {
        let (i, j) = (((x - self.x0) / self.h).floor(), ((y - self.y0) / self.h).floor());
        if i < 0.0 || j < 0.0 {
            return 0.0;
        }
        let c = j as usize * self.nx + i as usize;
        if self.land.get(c).copied().unwrap_or(false) { self.rate } else { 0.0 }
    }
}

/// LIVE CYCLE v3: the lens under the new land over years. The small v3 cycle runs `CY_S` s (default 600) at the steep coast; then the lava's
/// source is shut and the ground steps a week at a time (the liquid a second a week, so the water the ground gives the sea moves off) for
/// `CY_YEARS` years (default 10) with rain on the land at `CY_RAIN` m a year (default 0.71: Oahu's island-mean recharge, 792 Mgal/d over 593 mi2,
/// groundwater-B-hawaii.md; judgment: all of it taken as rain that soaks in). Each year: the columns under rock the lava made, their water's
/// fresh share by its salt (`lens`), their mean table over the sea, and the Dupuit-Ghyben-Herzberg head for the new land's width
/// (h^2 = N (L^2 - x^2) / (K (1 + 40)), groundwater-B-hawaii.md, at the middle of a strip L the land's half-width, K the young flow's).
#[test]
#[ignore]
fn probe_lens_years() {
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
    // LIVE CYCLE v4: `CY_GH=1`: each column a Ghyben-Herzberg lens (`Ground::lens`)
    let mut st = site(SiteCfg { v4: V4 { lens: env("CY_GH", 0.0) > 0.0, ..V4::default() }, ..small_v3(160.0) });
    eprint!("{}", st.log);
    for _ in 0..env("CY_S", 600.0) as usize {
        st.cy.tick(1.0);
    }
    v3_books(&st.cy).expect("the books after the cycle");
    st.cy.w.l.sources.clear();
    let l = &st.cy.w.l;
    let r = l.region;
    let [nx, ny, nz] = r.n;
    let mut land = vec![false; nx * ny];
    for j in 0..ny {
        for i in 0..nx {
            let top = (0..nz).rev().find(|&k| l.solid[(k * ny + j) * nx + i] != 0);
            land[j * nx + i] = top.is_some_and(|k| r.z0 + (k as f64 + 1.0) * r.h > 0.0);
        }
    }
    let n_new = (0..nx * ny).filter(|&c| land[c] && st.ground0[c] < 0.0).count();
    let n_land = land.iter().filter(|&&b| b).count();
    let rate = env("CY_RAIN", 0.71) * 1000.0 / (365.25 * 86400.0);
    let rain = LandRain { x0: r.x0, y0: r.y0, h: r.h, nx, land, rate };
    let years = env("CY_YEARS", 10.0) as usize;
    let week = 7.0 * 86400.0;
    let (lc, lf, lh, lg) = lens(&st);
    eprintln!("after the cycle: land {n_land} columns ({n_new} new); lens: {lc} columns, {:.1} t, fresh {lf:.4}, table {lh:.3} m over the sea", lg / 1e6);
    // the land's own columns (the porous coast, old and new): where rain falls and a lens can stand
    let land_mask = rain.land.clone();
    let (ac, af, ah, ag) = lens_over(&st, &land_mask);
    eprintln!("the land's columns: {ac} with water, {:.1} t, fresh {af:.4}, table {ah:.3} m over the sea", ag / 1e6);
    // the young flow's conductivity and the new land's half-width (the strip across the coast: new columns over the region's width)
    let (_, log_k) = crate::world::makeup::aquifer::set_lava_pores(crate::world::liquid::Set::Crystalline);
    let k_ms = 10f64.powf(log_k) * 1025.0 * 9.81 / 1.0e-3;
    let half_w = 0.5 * n_new as f64 * r.h * r.h / (nx as f64 * r.h);
    let n_m_s = rate / 1000.0;
    let dgh = (n_m_s * half_w * half_w / (k_ms * 41.0)).sqrt();
    eprintln!("Dupuit-Ghyben-Herzberg for the new land: half-width {half_w:.1} m, K {k_ms:.2e} m/s, N {:.2} m/yr: head {dgh:.2e} m, lens {:.2e} m deep", env("CY_RAIN", 0.71), 40.0 * dgh);
    let mut out = String::from("year,lens_cols,lens_t,fresh,table_m,land_cols,land_t,land_fresh,land_table_m,ground_salt_kg\n");
    for y in 1..=years {
        for _ in 0..52 {
            st.cy.w.tick(week, 1.0, Some(&rain));
            // what the boiling left (the boil log, the salt's crust): the cycle's step 2
            st.cy.salts();
        }
        if let Err(e) = v3_books(&st.cy) {
            panic!("year {y}: {e}");
        }
        let (lc, lf, lh, lg) = lens(&st);
        let (ac, af, ah, ag) = lens_over(&st, &land_mask);
        let gs = st.cy.w.gr.salt_books().0 as f64 / 1e6;
        eprintln!("year {y}: lens {lc} columns, {:.1} t, fresh {lf:.4}, table {lh:.3} m over the sea; the land's {ac} columns {:.1} t, fresh {af:.4}, table {ah:.3} m (Ghyben-Herzberg 40x: {:.2} m deep); ground water's salt {gs:.1} kg", lg / 1e6, ag / 1e6, 40.0 * ah);
        if st.cy.w.gr.lens.is_some() {
            // LIVE CYCLE v4: the land's lenses: their fresh water (t), its salt against the sea's, the interface's mean depth (m under the sea) against
            // 40 times the mean table, the deepest
            let gr = &st.cy.w.gr;
            let (mut fg, mut fm, mut zsum, mut hsum, mut n, mut deepest) = (0i64, 0i64, 0.0f64, 0.0f64, 0usize, 0.0f64);
            for c in 0..nx * ny {
                if !land_mask[c] {
                    continue;
                }
                let (a, b, _, _, zi) = gr.lens_layers(c);
                if a > 0 && zi.is_finite() {
                    fg += a;
                    fm += b;
                    zsum += -zi;
                    hsum += gr.head(c).unwrap_or(0.0);
                    n += 1;
                    deepest = deepest.max(-zi);
                }
            }
            let nn = n.max(1) as f64;
            eprintln!(
                "  the lenses: {n} columns, {:.1} t fresh at {:.3} mg/g (the sea's {:.2}: {:.4} of it); interface {:.2} m under the sea on average (40 x the table {:.3} m = {:.2}), the deepest {:.2} m",
                fg as f64 / 1e6,
                fm as f64 / fg.max(1) as f64,
                st.cy.sea_salt_mg_g,
                fm as f64 / fg.max(1) as f64 / st.cy.sea_salt_mg_g,
                zsum / nn,
                hsum / nn,
                40.0 * hsum / nn,
                deepest
            );
        }
        out.push_str(&format!("{y},{lc},{:.3},{lf:.5},{lh:.4},{ac},{:.3},{af:.5},{ah:.4},{gs:.2}\n", lg / 1e6, ag / 1e6));
    }
    let _ = std::fs::create_dir_all(&*OUT);
    std::fs::write(format!("{}/lens-years.csv", OUT.as_str()), &out).expect("written");
    // LIVE CYCLE v4: the lens by year (x: years)
    let rows: Vec<Vec<f64>> = out.lines().skip(1).map(|l| l.split(',').map(|v| v.parse().unwrap_or(0.0)).collect()).collect();
    chart(&format!("lens-years-gh{}.png", env("CY_GH", 0.0) as i64), "THE LAND'S GROUND WATER BY YEAR (X = YEARS)", &[
        ("THE LAND'S WATER T", [90, 150, 230], rows.iter().map(|r| (r[0], r[6])).collect()),
        ("ITS FRESH SHARE X10", [150, 230, 150], rows.iter().map(|r| (r[0], 10.0 * r[7].max(0.0))).collect()),
        ("TABLE MM OVER THE SEA", [230, 230, 220], rows.iter().map(|r| (r[0], 1000.0 * r[8].max(0.0))).collect()),
        ("GH INTERFACE CM UNDER THE SEA (40 X TABLE)", [230, 120, 100], rows.iter().map(|r| (r[0], 100.0 * 40.0 * r[8].max(0.0))).collect()),
    ]);
}

/// LIVE CYCLE v3: the cycle with every v3 switch on repeats to the bit.
#[test]
fn the_v3_cycle_repeats_to_the_bit() {
    let run = || {
        let mut st = site(small_v3(160.0));
        st.cy.hcl_v4(); // LIVE CYCLE v6: v4's HCl, so this test's digest stays its own version's
        for _ in 0..200 {
            st.cy.tick(1.0);
        }
        (st.cy.digest(), st.cy.books.steam_made_g, st.cy.w.l.ledger)
    };
    let (a, sa, la) = run();
    let (b, sb, lb) = run();
    eprintln!("v3 digests {a:016x} {b:016x}; steam {sa} g, {sb} g");
    assert!(sa > 0, "the run boiled sea water");
    assert_eq!(a, b, "the same start, the same cycle");
    assert_eq!(la, lb, "the same ledger");
}

/// The surface water's warmth by distance from the entry: per 20 m ring, the warmest top water cell (K) and the ring's mean (K).
fn water_warmth(st: &Site) -> Vec<(f64, f64, f64)> {
    let l = &st.cy.w.l;
    let r = l.region;
    let [nx, ny, nz] = r.n;
    let Some(e) = st.cy.entry_at() else { return Vec::new() };
    let mut rings: Vec<(f64, f64, usize)> = vec![(0.0, 0.0, 0); 16];
    for j in 0..ny {
        for i in 0..nx {
            let Some(k) = (0..nz).rev().find(|&k| l.grams(i, j, k).0 > 0) else { continue };
            let (x, y) = (r.x0 + (i as f64 + 0.5) * r.h, r.y0 + (j as f64 + 0.5) * r.h);
            let d = (x - e[0]).hypot(y - e[1]);
            let b = (d / 20.0) as usize;
            if b >= rings.len() {
                continue;
            }
            let t = l.cell_heat(i, j, k).0;
            // LIVE CYCLE v3: the warmest counts cells holding a kilogram or more: a cell of a few grams can sit up to a gram's
            // latent heat over its boil (whole grams, `heat::step`: t_sat + L / c_w, ~674 C here; its heat booked)
            if l.grams(i, j, k).0 >= 1000 {
                rings[b].0 = rings[b].0.max(t);
            }
            rings[b].1 += t;
            rings[b].2 += 1;
        }
    }
    rings.iter().enumerate().filter(|(_, x)| x.2 > 0).map(|(b, x)| (b as f64 * 20.0 + 10.0, x.0, x.1 / x.2 as f64)).collect()
}

/// The box's air at a point (map m, height over the sea): its temperature, K (None outside the box or in a closed cell).
fn air_t_at(st: &Site, x: f64, y: f64, z: f64) -> Option<f64> {
    let g = &st.cy.w.l.gas;
    let r = st.cy.w.l.region;
    // LIVE CYCLE v3: the box's air is padded beyond the region (`Gas::pad` columns each side; v2 sampled without them, 64 m off
    // to the south-west at 8 m cells and a pad of 8)
    let pad = g.pad as f64;
    let (fi, fj, fk) = ((x - r.x0) / g.h + pad, (y - r.y0) / g.h + pad, (z - r.z0) / g.h);
    if fi < 0.0 || fj < 0.0 || fk < 0.0 {
        return None;
    }
    let (i, j, k) = (fi as usize, fj as usize, fk as usize);
    if i >= g.n[0] || j >= g.n[1] || k >= g.n[2] {
        return None;
    }
    let c = (k * g.n[1] + j) * g.n[0] + i;
    (g.open[c] != 0).then(|| f64::from(g.t[c]))
}

/// A line chart (PNG): each series a colour, against time; the y range from the data (from nought). Labels as given.
/// LIVE CYCLE v4: the step's largest plume (`Gas::mtt_last`): [steam kg/s, top edge m, axis stop m, near field C, condensed share] and the land's
/// lenses (fresh t, the interface's mean depth m); NaN where there is none.
fn v4_row(st: &Site) -> [f64; 7] {
    let mut v = [f64::NAN; 7];
    if let Some(r) = st.cy.w.l.gas.mtt_last.iter().max_by(|a, b| a.steam_kg_s.total_cmp(&b.steam_kg_s)) {
        v[0] = st.cy.w.l.gas.mtt_last.iter().map(|r| r.steam_kg_s).sum();
        v[1] = r.top_edge;
        v[2] = r.end_z;
        v[3] = r.near_t - 273.15;
        v[4] = r.condensed;
    }
    let gr = &st.cy.w.gr;
    if gr.lens.is_some() {
        let (mut fg, mut zs, mut n) = (0i64, 0.0f64, 0usize);
        for c in 0..gr.salt.len() {
            let (a, _, _, _, zi) = gr.lens_layers(c);
            if a > 0 && zi.is_finite() {
                fg += a;
                zs += -zi;
                n += 1;
            }
        }
        v[5] = fg as f64 / 1e6;
        v[6] = if n > 0 { zs / n as f64 } else { 0.0 };
    }
    v
}

/// LIVE CYCLE v4: the run's v4 lines against the measured.
fn v4_report(st: &Site, t_end: f64, mtt_rows: &[(f64, [f64; 7], f64, f64)], foot: f64) -> String {
    let cy = &st.cy;
    let led = cy.w.l.ledger;
    let m = cy.measure(&st.ground0);
    let mut o = String::from("\n== LIVE CYCLE v4 ==\n");
    let q = led.lava_in_g as f64 / 1000.0 / cy.w.l.melt.density / t_end.max(1.0);
    let days = t_end / 86400.0;
    o.push_str(&format!(
        "new land (one definition from v4 on: the land standing over the sea where the sea was at the start, at the end, over the run's length): {:.0} m2 in {t_end:.0} s = {:.0} m2/day at {q:.2} m3/s of lava in ({:.0} m2/day per m3/s); Mattox & Mangan 1997: ~38,500 and ~18,500 m2/day in the first days of two deltas fed by 2-5 m3/s; PP1056: the 1971 Mauna Ulu delta 4.7e5 m2 over 67 days at >=2.3 m3/s, 7,000 m2/day on a steep coast (cycle4-mauna-ulu-delta.md); lava out through the walls {:.1} t ({:.1}% of the lava in)\n",
        m.new_land_m2, m.new_land_m2 / days, m.new_land_m2 / days / q.max(1e-9), led.lava_out_g as f64 / 1e6, 100.0 * led.lava_out_g as f64 / led.lava_in_g.max(1) as f64
    ));
    let set = m.set_kg.iter().sum::<f64>().max(1.0);
    let (on_floors, in_rock) = cy.w.l.granulated_now_g();
    o.push_str(&format!(
        "clasts: {:.1} t broken off ({:.1}% of the lava in): {:.1} t on floors, {:.1} t in rock; hyaloclastite by label {:.1}% of the set lava (made cells counted whole); by clast mass {:.1}% of the lava set (the ledger's grams; HSDP2: ~50% near shore, ~90% in the foreset; Moore 1973 via Soule 2021: Mauna Ulu's delta \"nearly entirely composed of fragmental lava\")\n",
        led.granulated_g as f64 / 1e6, 100.0 * led.granulated_g as f64 / led.lava_in_g.max(1) as f64, on_floors as f64 / 1e6, in_rock as f64 / 1e6,
        100.0 * m.set_kg[2] / set, 100.0 * led.granulated_g as f64 / 1000.0 / m.lava_set_kg.max(1.0)
    ));
    let sh = &cy.shore;
    o.push_str(&format!(
        "benches: {} collapses ({} wedges checked; least FS at the last check {:.3}); explosions {} (tephra jets {}, lithic {})\n",
        sh.benches.len(), sh.wedges, sh.fs_min, sh.explosions.len(), sh.explosions.iter().filter(|e| e.kind == 0).count(), sh.explosions.iter().filter(|e| e.kind == 1).count()
    ));
    for b in sh.benches.iter().take(20) {
        o.push_str(&format!(
            "  collapse at {:.0} s: edge {:?} toward {:?}, back {:.0} m, plane {:.0} deg, FS {:.3}; {} cells ({} coherent), {:.1} t, {:.0} m2 of land, bench {:.1} m thick\n",
            b.t_s, b.edge, b.dir, b.back_m, b.dip_deg, b.fs, b.cells, b.coherent, b.mass_t, b.land_m2, b.bench_m
        ));
    }
    if !sh.benches.is_empty() {
        let land: f64 = sh.benches.iter().map(|b| b.land_m2).sum();
        o.push_str(&format!(
            "  against the measured: {} collapses in {:.1} h (one per {:.0} s), {:.0} m2 of land in all (largest {:.0} m2); Lae'apuki 28 Nov 2005: 17.8 ha (830 x 320 m) in under 5 h; Kamokuna 31 Dec 2016: ~25 acres (10 ha); Lae'apuki 1996: every 2-3 weeks; small submarine slides 4-10 a day (cycle4-bench-collapse.md)\n",
            sh.benches.len(), t_end / 3600.0, t_end / sh.benches.len() as f64, land, sh.benches.iter().map(|b| b.land_m2).fold(0.0, f64::max)
        ));
    }
    for e in sh.explosions.iter().take(10) {
        o.push_str(&format!("  explosion at {:.0} s ({}): cell {:?}, {:.1} kg broken, {:.2} kg of steam, {:.3e} J to the water, the steam's pV work {:.0} J/kg\n", e.t_s, if e.kind == 0 { "tephra jet" } else { "lithic blast" }, e.cell, e.mass_kg, e.steam_kg, e.heat_j, e.work_j_kg));
    }
    o.push_str(&format!(
        "flash (water over its boil at the weight of the water over it boils where it stands): {:.1} t, {:.1}% of the steam made; the water over its boil now: worst {:.3} K\n",
        led.flashed_g as f64 / 1e6, 100.0 * led.flashed_g as f64 / led.made_g.max(1) as f64, cy.w.l.superheat().0
    ));
    let half: Vec<&[f64; 7]> = mtt_rows.iter().filter(|r| r.0 > 0.5 * t_end && r.1[0].is_finite()).map(|r| &r.1).collect();
    if !half.is_empty() {
        let mean = |i: usize| half.iter().map(|v| v[i]).sum::<f64>() / half.len() as f64;
        let inside = st.cy.w.l.gas.mtt_last.iter().any(|r| r.near_inside);
        o.push_str(&format!(
            "the steam's plume (integral, MTT alpha {} along, {} across the wind; wind {:.2} m/s): over the second half its steam {:.1} kg/s, the top of its edge {:.0} m over the sea, its axis stopped at {:.0} m, the air at 15 m downwind 10 m up {:.1} C (in the plume at the end: {inside}), condensed at the top {:.3}; Sansone et al. 2002: \"we estimate the plume height to be 300 m\" for 0.37-0.74 m3/s of lava, 36 C at 15 m downwind 10 m up; HVO: \"typically below about 300 m\"\n",
            crate::world::liquid::gas::MTT_ALPHA, crate::world::liquid::gas::MTT_ALPHA_WIND, st.cy.w.l.gas.wind[0].hypot(st.cy.w.l.gas.wind[1]), mean(0), mean(1), mean(2), mean(3), mean(4)
        ));
    }
    if cy.w.gr.lens.is_some() {
        let v = v4_row(st);
        o.push_str(&format!("the lens: {:.1} t of fresh water over the sea's in the region's columns, the interface {:.2} m under the sea on average (Ghyben-Herzberg: 40 x the table's height)\n", v[5], v[6]));
    }
    let _ = foot;
    o
}

/// LIVE CYCLE v4: a vertical section through the delta across the coast (north-south, through the vent's column): old rock grey, the lava's coherent rock
/// red-brown, its hyaloclastite tan, set floors (clasts) by their share, liquid lava orange, water blue by its warmth, the sea's level a line.
fn section_png(st: &Site, name: &str, title: &str) {
    use crate::world::react::png::{text, Img};
    let l = &st.cy.w.l;
    let r = l.region;
    let [nx, ny, nz] = r.n;
    let i = (((st.vent[0] - r.x0) / r.h) as usize).min(nx - 1);
    let sc = (1200 / ny).clamp(2, 8);
    let (w, hh) = (ny * sc + 20, nz * sc + 50);
    let mut img = Img::new(w, hh, [24, 26, 32]);
    text(&mut img, 4, 4, 2, [200, 200, 190], title);
    for k in 0..nz {
        for j in 0..ny {
            let idx = l.cell(i, j, k);
            let c = if l.solid[idx] != 0 {
                match l.made.get(&idx) {
                    Some(crate::world::liquid::Set::Hyaloclastite) => [190, 160, 110],
                    Some(_) => [140, 70, 50],
                    None => [90, 90, 90],
                }
            } else {
                let (gw, gl) = l.grams(i, j, k);
                let (_, fl, fs) = l.fills(i, j, k);
                if gl > 0 {
                    [240, 140, 40]
                } else if fs > 0.0 {
                    let f = (fs * 255.0) as u8;
                    [f.max(60), (f as f64 * 0.85) as u8, (f as f64 * 0.6) as u8]
                } else if gw > 0 {
                    let t = l.cell_heat(i, j, k).0 - 273.15;
                    let f = ((t - 20.0) / 80.0).clamp(0.0, 1.0);
                    [(40.0 + 200.0 * f) as u8, (80.0 + 40.0 * f) as u8, (200.0 - 120.0 * f) as u8]
                } else {
                    let _ = fl;
                    [10, 10, 14]
                }
            };
            let (x, y) = (10 + j * sc, 40 + (nz - 1 - k) * sc);
            for dy in 0..sc {
                for dx in 0..sc {
                    img.set(x + dx, y + dy, c);
                }
            }
        }
    }
    let k_sea = ((-r.z0) / r.h) as usize;
    if k_sea < nz {
        let y = 40 + (nz - k_sea) * sc;
        for x in 10..10 + ny * sc {
            if x % 4 < 2 {
                img.set(x, y, [120, 200, 230]);
            }
        }
    }
    text(&mut img, 10, hh - 10, 1, [170, 170, 160], &format!("N <- {} M ACROSS -> S; {} M CELLS; GREY ISLAND, RED-BROWN COHERENT LAVA ROCK, TAN HYALOCLASTITE / CLAST FLOORS, ORANGE LAVA, BLUE-RED WATER 20-100 C", ny as f64 * r.h, r.h));
    let _ = std::fs::create_dir_all(&*OUT);
    img.save(std::path::Path::new(&format!("{}/{name}", OUT.as_str()))).expect("saved");
}

fn chart(name: &str, title: &str, series: &[(&str, [u8; 3], Vec<(f64, f64)>)]) {
    use crate::world::react::png::{text, Img};
    let (w, h) = (900usize, 420usize);
    let (x0, y0, x1, y1) = (70usize, 40usize, 880usize, 380usize);
    let mut img = Img::new(w, h, [24, 26, 32]);
    text(&mut img, 8, 8, 2, [200, 200, 190], title);
    let tmax = series.iter().flat_map(|s| s.2.iter().map(|p| p.0)).fold(1.0f64, f64::max);
    let ymax = series.iter().flat_map(|s| s.2.iter().map(|p| p.1)).fold(1.0e-12f64, f64::max) * 1.05;
    for x in x0..=x1 {
        img.set(x, y1, [90, 90, 90]);
    }
    for y in y0..=y1 {
        img.set(x0, y, [90, 90, 90]);
    }
    text(&mut img, 4, y0, 1, [170, 170, 160], &format!("{ymax:.3e}"));
    text(&mut img, 4, y1 - 8, 1, [170, 170, 160], "0");
    text(&mut img, x1 - 80, y1 + 8, 1, [170, 170, 160], &format!("{tmax:.0} S"));
    for (n, (label, c, pts)) in series.iter().enumerate() {
        text(&mut img, x0 + 10, y0 + 6 + n * 12, 1, *c, label);
        let mut last: Option<(f64, f64)> = None;
        for &(t, v) in pts {
            let px = x0 as f64 + (t / tmax) * (x1 - x0) as f64;
            let py = y1 as f64 - (v.max(0.0) / ymax) * (y1 - y0) as f64;
            if let Some((lx, ly)) = last {
                let steps = ((px - lx).abs().max((py - ly).abs()) as usize).max(1);
                for s in 0..=steps {
                    let f = s as f64 / steps as f64;
                    img.set((lx + f * (px - lx)) as usize, (ly + f * (py - ly)) as usize, *c);
                }
            }
            last = Some((px, py));
        }
    }
    let _ = std::fs::create_dir_all(&*OUT);
    img.save(std::path::Path::new(&format!("{}/{name}", OUT.as_str()))).expect("saved");
}

/// THE LIVE CYCLE at seed 22's coast (docs/WORLD-CYCLE.md): the island's own lava down its tube into the sea for `CY_S` seconds (default two
/// hours) at `CY_H` m cells (default 2), with the weather and its twin; every number of the loop against the measured, written to
/// target/experiments/cycle/ (cycle-<tag>.txt, series-<tag>.csv, PNGs). `CY_TAG` names the run.
#[test]
#[ignore]
fn demo_live_cycle() {
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
    let tag = std::env::var("CY_TAG").unwrap_or_else(|_| "main".into());
    let h = env("CY_H", 2.0);
    let foot = env("CY_FOOT", 256.0);
    let sc = SiteCfg {
        h,
        nx: (foot / h) as usize,
        ny: (foot / h) as usize,
        q_m3_s: std::env::var("CY_Q").ok().and_then(|v| v.parse().ok()),
        air: true,
        twin: env("CY_TWIN", 1.0) > 0.0,
        air_top_m: env("CY_TOP", 1200.0),
        chunk_s: env("CY_CHUNK", 0.25),
        inland_m: env("CY_INLAND", 8.0),
        gas_m: env("CY_GAS", 8.0),
        south_m: env("CY_SOUTH", 16.0),
        gas_pad: env("CY_PAD", 8.0) as usize,
        open_sides: env("CY_OPEN", 1.0) > 0.0,
        coast_pores: env("CY_PORES", 1.0) > 0.0,
        film_boil: env("CY_FILM", 1.0) > 0.0,
        shore: env("CY_SHORE", 1.0) > 0.0,
        v3: V3::from_env(),
        v4: V4::from_env(),
    };
    let secs = env("CY_S", 7200.0) as usize;
    let wall = std::time::Instant::now();
    let mut st = site(sc);
    let _ = std::fs::create_dir_all(&*OUT);
    let mut log = st.log.clone();
    log.push_str(&format!("run {tag}: {secs} s at {h} m cells, {} m footprint; threads {}\n", foot, std::thread::available_parallelism().map(|n| n.get()).unwrap_or(0)));
    eprint!("{log}");
    let (ex, ey) = (st.vent[0], st.vent[1] - 300.0);
    let w0 = st.cy.air.as_ref().map(|a| Cycle::weather_water(a, ex, ey, 8000.0));
    let tw0 = st.cy.twin.as_ref().map(|a| Cycle::weather_water(a, ex, ey, 8000.0));
    let e0 = st.cy.air.as_ref().map(|a| (a.energy_total(), a.energy_in()));
    let mut csv = String::from(
        "t_s,lava_in_kg,steam_made_kg,steam_out_kg,steam_dry_kg,steam_recond_kg,steam_trapped_kg,air_vapour_kg,air_mist_kg,mist_back_kg,plume_rain_region_kg,plume_rain_beyond_kg,escaped_kg,to_weather_kg,weather_rain_kg,rain_fallen_kg,rain_soaked_kg,rain_liquid_kg,new_land_m2,sea_floor_m2,set_cryst_kg,set_glass_kg,set_hyalo_kg,set_pillow_kg,crust_mol,crust_cl_mol,hcl_mol,lava_to_water_j,convected_j,radiated_j,ground_j,steam_out_j,residual_j,plume_top_mist_m,plume_top_water_m,plume_centroid_m,wall_s,clasts_kg,fronts_held,delta_cols,delta_mean_m,delta_above_m,bursts,sealed_now,spray_kg,ground_salt_kg,lens_cols,lens_fresh,lens_head_m,flashed_kg,benches,bench_land_m2,explosions,lava_out_kg,mtt_steam_kg_s,mtt_top_edge_m,mtt_end_z_m,mtt_near_c,mtt_condensed,lens_fresh_t,lens_iface_m,fs_min\n",
    );
    let mut rows: Vec<(f64, Measure, Heat, Plume)> = Vec::new();
    let mut mtt_rows: Vec<(f64, [f64; 7], f64, f64)> = Vec::new();
    let mut first_off: Option<String> = None;
    let stop_off = env("CY_STOP_OFF", 0.0) > 0.0;
    let mut fullest = String::new();
    // LIVE CYCLE v3 diagnostic (`CY_HPROBE=1`): the lava's heat book across each pass of the liquid's sub-steps (`HeatProbe`)
    let hprobe = env("CY_HPROBE", 0.0) > 0.0;
    let mut hcsv = String::new();
    if hprobe {
        // `CY_HPROBE=2`: the salt book's passes only (the heat's sums are the probe's cost)
        st.cy.w.l.heat_probe = Some(Box::new(crate::world::liquid::HeatProbe { salt_only: env("CY_HPROBE", 0.0) > 1.0, ..Default::default() }));
        let salt_names: Vec<String> = crate::world::liquid::HeatProbe::NAMES.iter().map(|n| format!("salt_{n}_mg")).collect();
        hcsv.push_str(&format!(
            "t_s,residual_j,{},lava_in_rock_g,lw_lava_j,lw_water_j,clamp_pass_j,clamp_gran_j,lw_solid_j,lw_cold_j,{},salt_first_t,salt_first_pass\n",
            crate::world::liquid::HeatProbe::NAMES.join(","),
            salt_names.join(",")
        ));
    }
    // LIVE CYCLE v6 (`CY_EPISODES=n`): the bench. n flow episodes of `CY_EP_S` s each, a skip between them (the flow pauses, its liquid lava sets in place, `CY_COOL_N` cooling steps of
    // `CY_COOL_DT` s cool the clast piles and the sea comes in through their pores), then the flow again over what it left. The lava book and the heat book are checked at each skip.
    let episodes = env("CY_EPISODES", 0.0) as usize;
    if episodes > 0 {
        let ep_s = env("CY_EP_S", 300.0) as usize;
        let (cool_n, cool_dt) = (env("CY_COOL_N", 60.0) as usize, env("CY_COOL_DT", 60.0));
        let src0 = st.cy.w.l.sources.clone();
        let mut ep_log = String::from("EPISODES (v6): episode | flow s | lava in t | set in place t | heat residual J before/after the skip | cooled s | wedges | fronts' least FS | benches | explosions | new land m2 | made rock cells (coherent / hyaloclastite) | pore steam t | wall s\n");
        for e in 1..=episodes {
            st.cy.w.l.sources = src0.clone();
            for _ in 0..ep_s {
                st.cy.tick(1.0);
            }
            let lava_in = st.cy.books.lava_in_g as f64 / 1e6;
            st.cy.w.l.sources.clear();
            let r0 = st.cy.heat(st.water_t0).residual_j;
            let set_g = st.cy.skip_set_lava();
            st.cy.bench_check();
            let r1 = st.cy.heat(st.water_t0).residual_j;
            for _ in 0..cool_n {
                st.cy.cool(cool_dt, 1.0);
            }
            st.cy.bench_check();
            if let Err(err) = v3_books(&st.cy) {
                ep_log.push_str(&format!("  BOOKS OFF after episode {e}: {err}\n"));
            }
            let m = st.cy.measure(&st.ground0);
            let (mut coh, mut hy) = (0usize, 0usize);
            for (_, set) in st.cy.w.l.made.iter() {
                if *set == crate::world::liquid::Set::Hyaloclastite { hy += 1 } else { coh += 1 }
            }
            if let Some(m) = st.cy.bench_sheets {
                let line = format!("  SHEETS {e}: {}\n", st.cy.sheet_census(m));
                eprint!("{line}");
                ep_log.push_str(&line);
            }
            // LIVE CYCLE v7: where the made rock stands (`Cycle::bench_census`)
            {
                let c = st.cy.bench_census();
                let line = format!(
                    "  CENSUS {e}: coherent cells {} above the sea / {} under, hyaloclastite {} / {}; coherent buried under clasts {}; columns topped by coherent rock {} (with a lower neighbour: {}), by hyaloclastite {}; set floors hold {:.1} m3 of coherent lava and {:.1} m3 of clasts, {} columns topped by a floor of >= 0.25 cell of coherent lava ({} with a lower neighbour)\n",
                    c.coh_above, c.coh_below, c.hy_above, c.hy_below, c.coh_buried, c.cols_top_coh, c.coh_fronts, c.cols_top_hy,
                    c.floor_coh_m3, c.floor_clast_m3, c.floor_cols_coh, c.floor_cols_coh_lower
                );
                eprint!("{line}");
                ep_log.push_str(&line);
            }
            // LIVE CYCLE v8: the vent's state at the end of each episode (the no-lava episode 8 of v7's day-long run)
            {
                let l = &st.cy.w.l;
                let mut v = String::new();
                for src in l.sources.iter().chain(src0.iter()) {
                    let c = l.region.cell_of(src.at);
                    let desc = c.map_or("outside".to_string(), |(i, j, k)| {
                        let idx = l.cell(i, j, k);
                        format!("cell {i},{j},{k} solid {} made {:?} frozen {} g lava {} g water {} g", l.solid[idx], l.made.get(&idx), l.frozen_g(i, j, k), l.grams(i, j, k).1, l.grams(i, j, k).0)
                    });
                    v.push_str(&format!("[at {:.1},{:.1},{:.1} {} t {:.0}..{:.0}: {desc}] ", src.at[0], src.at[1], src.at[2], src.kg_s, src.from_s, src.to_s));
                }
                let line = format!("  VENT {e}: liquid clock {:.0} s, cycle clock {:.0} s, breakouts {}, sources now {} {v}\n", l.time, st.cy.time_s, st.cy.breakouts.len(), l.sources.len());
                eprint!("{line}");
                ep_log.push_str(&line);
            }
            let line = format!(
                "  {e} | {ep_s} | {lava_in:.1} | {:.1} | {r0:.2e} / {r1:.2e} (of {:.3e}) | {} | {} | {:.3} | {} | {} | {:.0} | {coh} / {hy} | {:.2} | {:.0}\n",
                set_g as f64 / 1e6, st.cy.heat(st.water_t0).lava_in_j, cool_n as f64 * cool_dt, st.cy.shore.wedges,
                if st.cy.shore.fs_min.is_finite() { st.cy.shore.fs_min } else { -1.0 }, st.cy.shore.benches.len(), st.cy.shore.explosions.len(),
                m.new_land_m2, st.cy.w.l.ledger.ground_steam_g as f64 / 1e6, wall.elapsed().as_secs_f64()
            );
            eprint!("{line}");
            ep_log.push_str(&line);
        }
        // LIVE CYCLE v8: each collapse: when, its edge, cells, mass and its volume (m3, the rock's own volume), the land it took, the bench's thickness, FS
        let mut prev_t = 0.0;
        ep_log.push_str("COLLAPSES (v8): t s | gap since the last s | edge | dir | cells (coherent) | mass t | rock m3 | land m2 | bench m | FS | dip deg\n");
        for b in st.cy.shore.benches.iter() {
            ep_log.push_str(&format!("  {:.0} | {:.0} | {:?} | {:?} | {} ({}) | {:.1} | {:.1} | {:.0} | {:.2} | {:.3} | {:.0}\n", b.t_s, b.t_s - prev_t, b.edge, b.dir, b.cells, b.coherent, b.mass_t, b.mass_t * 1000.0 / 2700.0, b.land_m2, b.bench_m, b.fs, b.dip_deg));
            prev_t = b.t_s;
        }
        ep_log.push_str(&format!("  shattered {:.1} t of coherent lava; sheet fronts read {}; undercut: notch {:.1} m summed over faces, {} made cells eroded off, {:.1} t of floor clasts moved\n", st.cy.shore.shattered_g as f64 / 1e6, st.cy.shore.sheet_fronts, st.cy.shore.notch_m, st.cy.shore.notch_cells, st.cy.shore.notch_floor_g as f64 / 1e6));
        eprint!("{ep_log}");
        std::fs::write(format!("{}/episodes-{tag}.txt", OUT.as_str()), &ep_log).expect("written");
    }
    for s in 1..=secs {
        st.cy.tick(1.0);
        if hprobe && s % 10 == 0 {
            st.cy.w.l.hprobe(0);
            let ht = st.cy.heat(st.water_t0);
            let p = st.cy.w.l.heat_probe.as_ref().expect("on");
            let by: Vec<String> = p.by.iter().map(|v| format!("{v:.12e}")).collect();
            let sb: Vec<String> = p.salt_by.iter().map(|v| v.to_string()).collect();
            let (sf_t, sf_p) = p.salt_first.map_or((-1.0, -1), |(t, q)| (t, q as i64));
            hcsv.push_str(&format!(
                "{s},{:.6e},{},{},{:.12e},{:.12e},{:.6e},{:.6e},{:.6e},{:.6e},{},{sf_t:.4},{sf_p}\n",
                ht.residual_j,
                by.join(","),
                p.lava_in_rock_g,
                p.extra[0],
                p.extra[1],
                p.extra[2],
                p.extra[3],
                p.extra[4],
                p.extra[5],
                sb.join(",")
            ));
            std::fs::write(format!("{}/hprobe-{tag}.csv", OUT.as_str()), &hcsv).expect("written");
        }
        let lava_off = st.cy.lava_off.is_some();
        if s % 60 == 0 || lava_off {
            let vol_g = st.cy.w.l.melt.density * st.cy.w.l.region.h.powi(3) * 1000.0;
            if let Some((c, g, f, w, open)) = st.cy.w.l.fullest_lava() {
                fullest.push_str(&format!(
                    "t {s}: fullest lava cell {c:?}: liquid {g} g ({:.2} x its volume), set {f} g, water {w} g, {open} open faces; lava book off {}\n",
                    g as f64 / vol_g,
                    st.cy.lava_book()
                ));
                std::fs::write(format!("{}/fullest-{tag}.txt", OUT.as_str()), &fullest).expect("written");
            }
        }
        if lava_off && stop_off {
            eprintln!("the lava book went off at {s} s: stopped (CY_STOP_OFF)");
            return;
        }
        // LIVE CYCLE v3: every book every tick (`v3_books`; v2 checked the wire's every minute)
        if first_off.is_none() {
            if let Err(e) = v3_books(&st.cy) {
                first_off = Some(format!("t {s}: {e}"));
            }
        }
        if s % 10 == 0 {
            let m = st.cy.measure(&st.ground0);
            let ht = st.cy.heat(st.water_t0);
            let p = st.cy.plume();
            csv.push_str(&format!(
                "{},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3},{:.1},{:.1},{:.1},{:.1},{:.1},{:.1},{},{},{},{:.4e},{:.4e},{:.4e},{:.4e},{:.4e},{:.4e},{:.1},{:.1},{:.1},{:.1}\n",
                s, m.lava_in_kg, m.steam_made_kg, m.steam_out_kg, st.cy.books.steam_dry_g as f64 / 1000.0, m.steam_recondensed_kg, m.steam_trapped_kg, m.air_vapour_kg, m.air_mist_kg, m.mist_back_kg, m.plume_rain_region_kg, m.plume_rain_beyond_kg,
                m.escaped_kg, m.to_weather_kg, m.weather_rain_kg, m.rain_fallen_kg, m.rain_soaked_kg, m.rain_liquid_kg, m.new_land_m2, m.sea_floor_covered_m2, m.set_kg[0], m.set_kg[1], m.set_kg[2], m.set_kg[3],
                m.crust_total_mol, m.crust_cl_mol, m.hcl_mol, ht.to_water_j, ht.convected_j, ht.radiated_j, ht.ground_j, ht.steam_out_j, ht.residual_j, p.top_mist_m, p.top_water_m, p.centroid_m, wall.elapsed().as_secs_f64()
            ));
            // LIVE CYCLE v3 columns
            csv.pop();
            let led = st.cy.w.l.ledger;
            let (dn, dm, _, da) = delta_thickness(&st);
            let (ln, lf, lh, _) = lens(&st);
            csv.push_str(&format!(
                ",{:.1},{},{dn},{dm:.3},{da:.3},{},{},{:.1},{:.3},{ln},{lf:.4},{lh:.4}\n",
                led.granulated_g as f64 / 1000.0,
                led.fronts_held,
                st.cy.shore.bursts.len(),
                st.cy.shore.sealed_now,
                led.spray_g as f64 / 1000.0,
                st.cy.w.gr.salt_books().0 as f64 / 1e6
            ));
            // LIVE CYCLE v4 columns
            csv.pop();
            let v4 = v4_row(&st);
            csv.push_str(&format!(
                ",{:.1},{},{:.0},{},{:.1},{:.2},{:.1},{:.1},{:.2},{:.4},{:.2},{:.3},{:.4}\n",
                led.flashed_g as f64 / 1000.0,
                st.cy.shore.benches.len(),
                st.cy.shore.benches.iter().map(|b| b.land_m2).sum::<f64>(),
                st.cy.shore.explosions.len(),
                led.lava_out_g as f64 / 1000.0,
                v4[0], v4[1], v4[2], v4[3], v4[4], v4[5], v4[6],
                if st.cy.shore.fs_min.is_finite() { st.cy.shore.fs_min } else { -1.0 }
            ));
            mtt_rows.push((s as f64, v4, led.flashed_g as f64 / 1e6, st.cy.shore.benches.len() as f64));
            rows.push((s as f64, m, ht, p));
        }
        if s % 600 == 0 || s == secs {
            snap(&st, &format!("{tag}-{s:05}.png"), &format!("LIVE CYCLE {tag} T {s} S"));
            if s % 1800 == 0 || s == secs {
                section_png(&st, &format!("{tag}-section-{s:05}.png"), &format!("LIVE CYCLE {tag}: THE DELTA ACROSS THE COAST AT T {s} S"));
            }
            std::fs::write(format!("{}/series-{tag}.csv", OUT.as_str()), &csv).expect("written");
            let line = report(&st);
            std::fs::write(format!("{}/progress-{tag}.txt", OUT.as_str()), format!("{log}{line}wall {:.0} s\n", wall.elapsed().as_secs_f64())).expect("written");
            eprint!("{line}");
        }
    }
    // LIVE CYCLE v5 (`CY_SKIP=1`): the flow pauses; its liquid lava sets in place; the benches that stand are weighed; the box runs on `CY_SKIP_TICKS` s (the sea meets the new rock)
    if std::env::var("CY_SKIP").map_or(false, |v| v == "1") {
        let before = st.cy.books.lava_in_g;
        st.cy.w.l.sources.clear(); // the flow pauses (no lava in) over the skip
        let g = st.cy.skip_set_lava();
        st.cy.bench_check();
        eprintln!("SKIP: {:.1} t of liquid lava set in place (lava in {:.1} t); benches at the check: {} wedges, least FS {:.3}", g as f64 / 1e6, before as f64 / 1e6, st.cy.shore.wedges, st.cy.shore.fs_min);
        for _ in 0..std::env::var("CY_SKIP_TICKS").ok().and_then(|v| v.parse().ok()).unwrap_or(120usize) {
            st.cy.tick(1.0);
        }
        let ht = st.cy.heat(st.water_t0);
        let (a, b) = (ht.residual_j, ht.lava_in_j);
        eprintln!("SKIP: after the run-on, heat book residual {a:.3e} of {b:.3e} J in; benches {} collapses, {} wedges, least FS {:.3}", st.cy.shore.benches.len(), st.cy.shore.wedges, st.cy.shore.fs_min);
    }
    // ---- the closing books and the comparisons ----
    let cy = &st.cy;
    let m = cy.measure(&st.ground0);
    let ht = cy.heat(st.water_t0);
    let p = cy.plume();
    let b = cy.w.books();
    let t_end = secs as f64;
    let half = rows.iter().find(|r| r.0 >= 0.5 * t_end).cloned();
    let mut o = log.clone();
    o.push_str(&format!("\n== THE BOOKS AT {t_end:.0} S ==\n{}", report(&st)));
    o.push_str(&format!("every book every tick (v3_books): {}\n", first_off.clone().unwrap_or_else(|| "exact".into())));
    o.push_str(&format!(
        "SET CELLS FULL (the liquid's own set_lava, LIVE CYCLE v2): water pushed out of cells their set lava filled {:.2} t; cells left open with no open cell round them {}; full set cells open now {}\n",
        cy.w.l.ledger.set_displaced_g as f64 / 1e6,
        cy.w.l.ledger.set_stuck,
        cy.w.l.full_set_open()
    ));
    o.push_str(&format!(
        "LAVA (g): in {} = liquid + set + rock + taken out, off by {} now; every tick: {}; the vent's breakouts (its cell over {} x its volume of melt): {}\n",
        cy.w.l.ledger.lava_in_g,
        cy.lava_book(),
        cy.lava_off.map_or("exact".to_string(), |(t, g)| format!("first off at {t:.0} s by {g} g")),
        VENT_FULL,
        if cy.breakouts.is_empty() {
            "none".to_string()
        } else {
            cy.breakouts
                .iter()
                .map(|(t, a, b)| match b {
                    Some(b) => format!("{t:.0} s up {:.1} m to z {:.1}", b[2] - a[2], b[2]),
                    None => format!("{t:.0} s: no open cell above, the flow stopped"),
                })
                .collect::<Vec<_>>()
                .join("; ")
        }
    ));
    // water: from the sea's boiling to the weather and back
    let boiled = m.steam_made_kg;
    o.push_str(&format!(
        "WATER (kg): steam made {boiled:.1} (left the water {:.1}; in cells boiled dry {:.1}); of what left the water: still in the box's air {:.1} vapour + {:.1} mist; settled back as mist {:.1}; rained out of the plume {:.1} (on the region {:.1}, beyond {:.1}); escaped the box {:.1}, all handed to the weather ({:.1}); the weather's rain handed back {:.3}; rain on the region {:.1}: soaked in {:.1}, onto the liquid (back to the sea or standing on land) {:.1}; water standing on land now {:.1}\n",
        m.steam_out_kg, cy.books.steam_dry_g as f64 / 1000.0, m.air_vapour_kg, m.air_mist_kg, m.mist_back_kg, m.plume_rain_region_kg + m.plume_rain_beyond_kg, m.plume_rain_region_kg, m.plume_rain_beyond_kg, m.escaped_kg, m.to_weather_kg, m.weather_rain_kg, m.rain_fallen_kg, m.rain_soaked_kg, m.rain_liquid_kg, m.water_on_land_kg
    ));
    let spray = cy.w.l.ledger.spray_g as f64 / 1000.0;
    let closed = m.steam_out_kg + cy.w.l.ledger.ground_steam_g as f64 / 1000.0 - cy.w.l.ledger.ground_steam_condensed_g as f64 / 1000.0 + spray;
    let accounted = m.air_vapour_kg + m.air_mist_kg + m.mist_back_kg + m.plume_rain_region_kg + m.plume_rain_beyond_kg + m.escaped_kg;
    o.push_str(&format!("  the air's water: in {closed:.3} kg (boiled out of the sea {:.3}, the pores' steam to the air {:.3}, LIVE CYCLE v3's spray {spray:.3}), accounted {accounted:.3} kg (the box's excess vapour counts the air's own vapour condensed in the plume as negative)\n", m.steam_out_kg, closed - m.steam_out_kg - spray));
    o.push_str(&format!(
        "ELEMENTS: salt crust laid {} mol ({} Na, {} Cl, {} Mg, {} Ca, {} K, {} S), HCl to the air {} mol ({:.2} kg); the chemistry's moles {}\n",
        m.crust_total_mol, m.crust_na_mol, m.crust_cl_mol, cy.books.crust_mol[El::Mg as usize], cy.books.crust_mol[El::Ca as usize], cy.books.crust_mol[El::K as usize], cy.books.crust_mol[El::S as usize], m.hcl_mol, m.hcl_mol as f64 * 36.46e-3,
        if b.react == b.react0 { "unchanged (exact)".to_string() } else { "MOVED".to_string() }
    ));
    {
        // LIVE CYCLE v5: where the HCl went. Owed = 2 per Mg the crust laid (E&G's maximum share); made = left the water; the rest stayed MgCl2.
        let b = &cy.books;
        let mg_laid = cy.books.crust_mol[crate::world::matter::El::Mg as usize] + cy.books.crust_back_mol[crate::world::matter::El::Mg as usize] * 0;
        let sea_dry_t = mg_laid as f64 / 0.0528 / 1e3;
        let m5 = cy.measure(&st.ground0);
        o.push_str(&format!(
            "HCL SPLIT (v5): owed {:.0} mol (2 x {} Mg laid = {:.0} t of sea water boiled to the crust, {:.1}% of the {:.0} t of steam made); sent {} mol; kept back by the steam that recondensed {:.0} mol, by the equilibrium {:.0} mol; Mg returned to the body by dissolved crust {} mol; steam out {:.0} t ({:.1}% of made); HCl/H2O in the steam out {:.2e}, in the steam made {:.2e} (molar)\n",
            b.hcl_owed, mg_laid, sea_dry_t, 100.0 * sea_dry_t / (m5.steam_made_kg / 1e3).max(1e-9), m5.steam_made_kg / 1e3, b.hcl_mol, b.hcl_back_steam, b.hcl_back_eq,
            cy.books.crust_back_mol[crate::world::matter::El::Mg as usize], m5.steam_out_kg / 1e3, 100.0 * m5.steam_out_kg / m5.steam_made_kg.max(1e-9),
            b.hcl_mol as f64 / (m5.steam_out_kg * 1000.0 / 18.015).max(1e-9), b.hcl_mol as f64 / (m5.steam_made_kg * 1000.0 / 18.015).max(1e-9),
        ));
    }
    {
        // LIVE CYCLE v5: where the lava and the steam went, by the water's depth (bands: over the sea, 0-4, 4-8, 8-12, 12-16, 16-24, 24-32, >32 m)
        let led = &cy.w.l.ledger;
        let pct = |v: &[i64; 8]| {
            let t = v.iter().sum::<i64>().max(1) as f64;
            v.iter().map(|&x| format!("{:.1}", 100.0 * x as f64 / t)).collect::<Vec<_>>().join(" ")
        };
        let gt = led.clast_break_g.iter().sum::<i64>().max(1) as f64;
        o.push_str(&format!(
            "DEPTH TRACE (v5), % by depth band over/0-4/4-8/8-12/12-16/16-24/24-32/>32 m: clasts broke {} | came to rest {} ({:.0} t; mean run {:.2} cells of {} m) | steam made {} ({:.0} t)\n",
            pct(&led.clast_break_g), pct(&led.clast_land_g), gt / 1e6, led.clast_run_gcells as f64 / gt, cy.w.l.region.h, pct(&cy.books.boil_band_g), cy.books.steam_made_g as f64 / 1e6,
        ));
        // LIVE CYCLE v6: the made hyaloclastite as a porous body: its cells, the pore water they hold (of what they could), what the heat field says of them
        {
            let l = &cy.w.l;
            let [nx, ny, _] = l.region.n;
            let h3 = l.region.h.powi(3);
            let (mut n_h, mut n_pored, mut cap_g, mut wet_g, mut n_hot, mut n_in_field, mut j_over, mut t_sum) = (0usize, 0usize, 0i64, 0i64, 0usize, 0usize, 0.0f64, 0.0f64);
            for (&x, &set) in l.made.iter() {
                if set != crate::world::liquid::Set::Hyaloclastite {
                    continue;
                }
                n_h += 1;
                let (i, j, k) = (x % nx, (x / nx) % ny, x / (nx * ny));
                let c = cy.w.gr.cell_capacity(i, j, k);
                if c > 0 {
                    n_pored += 1;
                    cap_g += c;
                    wet_g += cy.w.gr.cell_static(i, j, k) + cy.w.gr.cell_grams(i, j, k);
                }
                if let Some(cell) = cy.w.r.heat.cells.get(&[i as i32, j as i32, k as i32]) {
                    n_in_field += 1;
                    t_sum += cell.t;
                    if cell.t > 373.15 {
                        n_hot += 1;
                    }
                    j_over += cell.cap * h3 * (cell.t - cy.w.r.heat.far_k).max(0.0);
                }
            }
            o.push_str(&format!(
                "PORE TRACE (v6): made hyaloclastite cells {n_h} (with pores {n_pored}: they hold {:.1} t of water of the {:.1} t they could); in the heat field {n_in_field} (mean {:.0} K, over the boil {n_hot}); the heat they hold over the far ground {:.3e} J; the pores' steam {:.2} t (condensed again {:.2} t)\n",
                wet_g as f64 / 1e6,
                cap_g as f64 / 1e6,
                t_sum / n_in_field.max(1) as f64,
                j_over,
                led.ground_steam_g as f64 / 1e6,
                led.ground_steam_condensed_g as f64 / 1e6
            ));
        }
    }
    {
        let by_el = |v: &[i64; N_EL]| {
            let mut parts: Vec<(i64, usize)> = (0..N_EL).filter(|&e| v[e] != 0).map(|e| (v[e], e)).collect();
            parts.sort_by(|a, b| b.0.cmp(&a.0));
            parts.iter().take(10).map(|(n, e)| format!("{} {n}", crate::world::matter::ELS[*e].name())).collect::<Vec<_>>().join(", ")
        };
        let standing: i64 = cy.books.crust_at.values().map(|v| v.iter().sum::<i64>()).sum();
        o.push_str(&format!(
            "  the crust by element (mol, largest first): {}; dissolved again by water come back (the liquid's salt per cell): {} mol ({}); standing in {} cells: {} mol\n",
            by_el(&cy.books.crust_mol),
            cy.books.crust_back_mol.iter().sum::<i64>(),
            by_el(&cy.books.crust_back_mol),
            cy.books.crust_at.len(),
            standing
        ));
    }
    let q_in = ht.lava_in_j;
    o.push_str(&format!(
        "HEAT (J): lava in {q_in:.4e}; still in the liquid lava {:.4e} ({:.1}%); set (held by rock from then) {:.4e} ({:.2}%); radiated {:.4e} ({:.2}%); to the air {:.4e} ({:.2}%); to the rock {:.4e} ({:.2}%); to the water {:.4e} ({:.2}%: latent {:.4e}, the water's warmth {:.4e}); the steam carried into the air {:.4e}; latent handed to the weather {:.4e}; residual {:.4e} ({:.2e} of in)\n",
        ht.lava_now_j, 100.0 * ht.lava_now_j / q_in, ht.lava_set_j, 100.0 * ht.lava_set_j / q_in, ht.radiated_j, 100.0 * ht.radiated_j / q_in, ht.convected_j, 100.0 * ht.convected_j / q_in, ht.ground_j, 100.0 * ht.ground_j / q_in,
        ht.to_water_j, 100.0 * ht.to_water_j / q_in, ht.latent_j, ht.water_sensible_j, ht.steam_out_j, ht.to_weather_latent_j, ht.residual_j, ht.residual_j / q_in
    ));
    o.push_str(&format!(
        "GLASS: set {:.1} t: crystalline {:.1}, glassy crust {:.1}, hyaloclastite {:.1}, pillow {:.1}; new land {:.0} m2, sea floor covered {:.0} m2\n",
        m.lava_set_kg / 1e3, m.set_kg[0] / 1e3, m.set_kg[1] / 1e3, m.set_kg[2] / 1e3, m.set_kg[3] / 1e3, m.new_land_m2, m.sea_floor_covered_m2
    ));
    // the weather and its twin
    if let (Some(a), Some(w0)) = (cy.air.as_ref(), w0) {
        let w1 = Cycle::weather_water(a, ex, ey, 8000.0);
        let bud = &a.acc;
        o.push_str(&format!("WEATHER: received {:.1} kg of vapour (from_below {:.1} kg, its latent {:.3e} J); drained for the region {:.3} kg; its water {:+.1} kg, its rain everywhere {:+.1} kg, within 8 km of the entry {:+.1} kg\n", m.to_weather_kg, bud.from_below, bud.from_below_heat, bud.drain, w1.0 - w0.0, w1.1 - w0.1, w1.2 - w0.2));
        if let (Some(t), Some(tw0)) = (cy.twin.as_ref(), tw0) {
            let t1 = Cycle::weather_water(t, ex, ey, 8000.0);
            o.push_str(&format!(
                "  against its twin (never handed the steam): water {:+.1} kg, rain everywhere {:+.1} kg, rain within 8 km {:+.1} kg, energy {:+.3e} J (the steam's own effect on the weather)\n",
                (w1.0 - w0.0) - (t1.0 - tw0.0), (w1.1 - w0.1) - (t1.1 - tw0.1), (w1.2 - w0.2) - (t1.2 - tw0.2), a.energy_total() - t.energy_total()
            ));
        }
        if let Some(e0) = e0 {
            o.push_str(&format!("  its energy book: change {:.4e} J, budget in {:.4e} J\n", a.energy_total() - e0.0, a.energy_in() - e0.1));
        }
    }
    // ---- against the measured ----
    o.push_str("\n== AGAINST THE MEASURED ==\n");
    let q = st.q_m3_s;
    if let Some((t_h, mh, hh, _)) = half.clone() {
        let dt = t_end - t_h;
        // the steam out of the water (net: what boils, rises as bubbles and recondenses in the water is made again and again)
        let steam_rate = (m.steam_out_kg - mh.steam_out_kg) / dt;
        let ideal = cy.w.l.melt.density / 2.8;
        o.push_str(&format!(
            "steam out of the water: {steam_rate:.2} kg/s over the second half ({:.2} kg/s per m3/s of lava); Edmonds & Gerlach 2006's ideal contact: ~1 kg of sea water per 2.8 kg of lava, {ideal:.0} kg/s per m3/s of this lava: the sim boils {:.2}% of it (cycle-entry-steam.md 1; their own verdict: \"only a small fraction of the lava will have thermal contact with the seawater\")\n",
            steam_rate / q, 100.0 * steam_rate / q / ideal
        ));
        let to_w = (ht.to_water_j - hh.to_water_j) / dt;
        o.push_str(&format!("  the lava's heat to the sea {:.3e} W ({:.3e} J/day; per m3/s {:.3e} J/day); Sansone et al. 1991: 2.6-4.7e14 J/day for 0.58-1.04 m3/s entering (their assumption: all the lava's heat, cycle-entry-steam.md 7)\n", to_w, to_w * 86400.0, to_w * 86400.0 / q));
        let hcl_rate = (m.hcl_mol - mh.hcl_mol) as f64 / dt;
        let h2o_rate = (m.steam_out_kg - mh.steam_out_kg) / dt / 0.018015;
        o.push_str(&format!(
            "HCl: {:.3} kg/s ({:.2} t/d) over the second half; molar HCl/H2O {:.2e}; Edmonds & Gerlach 2006 measured plume HCl/H2O mean 3.3e-4 (80% within 1e-4 to 1e-3), small pahoehoe entries 3-30 t/d, ideal 3.7 kg/s per m3/s\n",
            hcl_rate * 0.03646, hcl_rate * 0.03646 * 86.4, if h2o_rate > 0.0 { hcl_rate / h2o_rate } else { 0.0 }
        ));
        let land_rate = (m.new_land_m2 - mh.new_land_m2) / dt * 86400.0;
        o.push_str(&format!(
            "delta: new land {:.0} m2 at the end, {land_rate:.0} m2/day over the second half ({:.0} m2/day per m3/s); Mattox & Mangan 1997: ~38,500 and ~18,500 m2/day in the first days of two deltas fed by 2-5 m3/s tubes; Kamokuna 2016: ~600 m2/day averaged over five months, 270 m2/day in 2017; Kapoho 2018: ~45,000-70,000 m2/day at 50-500 m3/s (cycle-delta.md, diorama2-volcano.md B1)\n",
            m.new_land_m2, land_rate / q
        ));
    }
    let set = m.set_kg.iter().sum::<f64>().max(1.0);
    let sub = m.set_kg[2] + m.set_kg[3];
    o.push_str(&format!(
        "hyaloclastite: {:.1}% of the set lava ({:.1}% of what set in water); HSDP2 (Stolper 2009): near-shore facies massive basalt and hyaloclastite \"in roughly equal amounts\", the foreset interval ~90% hyaloclastite; Moore 1973: \"Most of the pahoehoe streams pouring over the sea cliff are quenched and shattered\"; Soule 2021: 2018's deltas \"largely coarse-grained volcanic breccias and intact lava flows\" (cycle-delta.md 3)\n",
        100.0 * m.set_kg[2] / set, if sub > 0.0 { 100.0 * m.set_kg[2] / sub } else { 0.0 }
    ));
    let rb = (m.plume_rain_region_kg + m.mist_back_kg) / m.steam_out_kg.max(1.0e-9);
    o.push_str(&format!(
        "rain-back near the entry: {:.2}% of the steam that left the water came back down on the {:.0} m region (rained {:.1} kg, mist settled {:.1} kg), {:.2}% rained beyond it, {:.1}% left for the weather; no measured fraction was found (cycle-entry-plume.md 2: \"It is not known how far downwind harmful constituents drift\"); Sansone 2002's deposition model (0.5 cm/s through 300 m at 7 m/s) puts {:.2e} of the plume down over the region's {:.0} m (derived)\n",
        100.0 * rb, foot, m.plume_rain_region_kg, m.mist_back_kg, 100.0 * m.plume_rain_beyond_kg / m.steam_out_kg.max(1.0e-9), 100.0 * m.escaped_kg / m.steam_out_kg.max(1.0e-9), foot / 7.0 / (300.0 / 0.005), foot
    ));
    // plume rise
    let g = &cy.w.l.gas;
    let prof = g.amb_t.clone().unwrap_or_default();
    let r = cy.w.l.region;
    let k300 = (((300.0 - r.z0) / g.h) as usize).min(prof.len().saturating_sub(1));
    let k0 = (((0.0 - r.z0) / g.h).max(0.0) as usize).min(k300);
    let amb = cy.w.l.amb;
    let lapse = if k300 > k0 { (f64::from(prof[k300]) - f64::from(prof[k0])) / ((k300 - k0) as f64 * g.h) } else { 0.0 };
    let t_a = f64::from(*prof.get(k0).unwrap_or(&(amb.t_k as f32)));
    let n2 = amb.g / t_a * (lapse + amb.g / crate::world::liquid::props::CP_AIR);
    if let Some((t_h, _, hh, _)) = half.clone() {
        let dt = t_end - t_h;
        let q_dry = (ht.convected_j - hh.convected_j) / dt;
        let q_moist = q_dry + (ht.steam_out_j - hh.steam_out_j) / dt;
        let rho = amb.air_density(t_a);
        let f_dry = amb.g * q_dry / (rho * crate::world::liquid::props::CP_AIR * t_a);
        let f_moist = amb.g * q_moist / (rho * crate::world::liquid::props::CP_AIR * t_a);
        let n = n2.max(1.0e-8).sqrt();
        o.push_str(&format!(
            "plume: top of the mist {:.0} m, of the excess water {:.0} m, its centroid {:.0} m (the box's air to {:.0} m); the air it stands in: lapse {:.2} K/km, N {:.4} /s, wind {:.2} m/s; the heat into the air {:.3e} W (with the steam's {:.3e} W): F {:.1} m4/s3 ({:.1} with the steam): Briggs' calm-air point plume rises to z_max = 3.76 (F/N^3)^1/4 = {:.0} m ({:.0} m) (diorama2-volcano.md C1; a wind bends it lower); observed: \"plume height to be 300 m\" (Sansone 2002, video), \"typically below about 300 m\" (USGS 2017, anecdotal), drone sampling ~100 m above the 2018 entry (Mason 2021) (cycle-entry-plume.md 1)\n",
            p.top_mist_m, p.top_water_m, p.centroid_m, r.z0 + g.n[2] as f64 * g.h, lapse * 1000.0, n, g.wind[0].hypot(g.wind[1]), q_dry, q_moist, f_dry, f_moist, briggs_rise_m(f_dry, n), briggs_rise_m(f_moist, n)
        ));
    }
    if let Some(e) = cy.entry_at() {
        let wv = g.wind;
        let ws = wv[0].hypot(wv[1]).max(1.0e-9);
        let (dx, dy) = (wv[0] / ws * 15.0, wv[1] / ws * 15.0);
        let t15 = air_t_at(&st, e[0] + dx, e[1] + dy, 10.0);
        o.push_str(&format!(
            "the plume's air 15 m downwind of the entry's middle ({:.0}, {:.0}), 10 m over the sea: {} (the layer's own {:.1} C); Sansone 2002 sampled it there at 36 C\n",
            e[0], e[1], t15.map_or("closed or outside".to_string(), |t| format!("{:.1} C", t - 273.15)), f64::from(prof[((10.0 - r.z0) / g.h) as usize]) - 273.15
        ));
        // LIVE CYCLE v3: the plume's near field, the warmest air in each column downwind (to 200 m up), and round the entry
        o.push_str(&format!("the plume's near field ({:.0} m air cells), the warmest air to 200 m up by distance downwind of the entry's middle: ", g.h));
        for d in [0.0, 8.0, 16.0, 24.0, 40.0, 64.0] {
            let (x, y) = (e[0] + wv[0] / ws * d, e[1] + wv[1] / ws * d);
            let mut best: Option<(f64, f64)> = None;
            let mut z = 0.5 * g.h;
            while z <= 200.0 {
                if let Some(t) = air_t_at(&st, x, y, z)
                    && best.is_none_or(|b| t > b.0)
                {
                    best = Some((t, z));
                }
                z += g.h;
            }
            o.push_str(&match best {
                Some((t, z)) => format!("{d:.0} m {:.1} C at {z:.0} m; ", t - 273.15),
                None => format!("{d:.0} m closed; "),
            });
        }
        let mut best: Option<(f64, [f64; 3])> = None;
        let mut dy = -32.0;
        while dy <= 32.0 {
            let mut dx = -32.0;
            while dx <= 32.0 {
                let mut z = 0.5 * g.h;
                while z <= 100.0 {
                    if let Some(t) = air_t_at(&st, e[0] + dx, e[1] + dy, z)
                        && best.is_none_or(|b| t > b.0)
                    {
                        best = Some((t, [dx, dy, z]));
                    }
                    z += g.h;
                }
                dx += g.h;
            }
            dy += g.h;
        }
        if let Some((t, at)) = best {
            o.push_str(&format!("the warmest air within 32 m of the entry under 100 m: {:.1} C at ({:+.0}, {:+.0}) m, {:.0} m up\n", t - 273.15, at[0], at[1], at[2]));
        }
    }
    let ww = water_warmth(&st);
    o.push_str("the sea's surface by distance from the entry (warmest, mean C): ");
    for (d, tmax, tmean) in &ww {
        o.push_str(&format!("{d:.0} m {:.1}/{:.1}; ", tmax - 273.15, tmean - 273.15));
    }
    // LIVE CYCLE v3: the warmest surface water's cell (what it holds), and how much of the surface is past its boil
    {
        let l = &st.cy.w.l;
        let [nx, ny, nz] = l.region.n;
        let t_boil = crate::world::liquid::props::t_sat(l.amb.p_pa);
        let (mut best, mut small, mut past, mut cols) = (None::<(f64, [usize; 3])>, None::<(f64, [usize; 3])>, 0usize, 0usize);
        for j in 0..ny {
            for i in 0..nx {
                let Some(k) = (0..nz).rev().find(|&k| l.grams(i, j, k).0 > 0) else { continue };
                cols += 1;
                let t = l.cell_heat(i, j, k).0;
                if t > t_boil + 1.0 {
                    past += 1;
                }
                let slot = if l.grams(i, j, k).0 >= 1000 { &mut best } else { &mut small };
                if slot.is_none_or(|b| t > b.0) {
                    *slot = Some((t, [i, j, k]));
                }
            }
        }
        let cell = |b: Option<(f64, [usize; 3])>| {
            b.map_or("none".to_string(), |(t, [i, j, k])| {
                let (gw, gl) = l.grams(i, j, k);
                format!("{:.1} C in cell [{i}, {j}, {k}] ({gw} g of water, {gl} g of lava, {} g set)", t - 273.15, l.frozen_g(i, j, k))
            })
        };
        o.push_str(&format!(
            "\n  the warmest surface water holding a kilogram or more: {}; under a kilogram: {} (whole grams: a gram's latent heat over the boil at most); {past} of {cols} surface cells over the sea level's boil ({:.1} C)",
            cell(best),
            cell(small),
            t_boil - 273.15
        ));
    }
    o.push_str("\n  measured: 88 C at the contact, a thin surface layer of 38-68 C near the entry (USGS HVO 1998, lava-flow-heat.md 4e); 60 C to ~50 m offshore and 44 C past 300 m in the upper 1-2 m at Kamokuna (USGS 2017, cycle-delta.md 2a); 38-46 C ~100 m offshore (Sansone 1991, cycle-entry-steam.md 7)\n");
    let cost = cy.cost_s;
    o.push_str(&format!(
        "\ncost: wall {:.0} s for {t_end:.0} s ({:.2} s a second): wire {:.0} s, salts {:.1} s, plume rain {:.1} s, the weather {:.1} s; digest {:016x}\n",
        wall.elapsed().as_secs_f64(), wall.elapsed().as_secs_f64() / t_end, cost[0], cost[1], cost[2], cost[3], cy.digest()
    ));
    o.push_str(&v4_report(&st, t_end, &mtt_rows, foot));
    std::fs::write(format!("{}/cycle-{tag}.txt", OUT.as_str()), &o).expect("written");
    std::fs::write(format!("{}/series-{tag}.csv", OUT.as_str()), &csv).expect("written");
    eprint!("{o}");
    chart(&format!("{tag}-v4.png"), &format!("LIVE CYCLE {tag}: V4 SERIES"), &[
        ("PLUME TOP EDGE M", [230, 230, 220], mtt_rows.iter().map(|r| (r.0, r.1[1])).collect()),
        ("PLUME AXIS STOP M", [200, 170, 120], mtt_rows.iter().map(|r| (r.0, r.1[2])).collect()),
        ("NEAR FIELD C X10", [230, 120, 100], mtt_rows.iter().map(|r| (r.0, r.1[3] * 10.0)).collect()),
        ("FLASHED T", [120, 200, 230], mtt_rows.iter().map(|r| (r.0, r.2)).collect()),
        ("BENCH COLLAPSES X50", [150, 230, 150], mtt_rows.iter().map(|r| (r.0, r.3 * 50.0)).collect()),
    ]);
    if let Some(r) = st.cy.w.l.gas.mtt_last.iter().max_by(|a, b| a.steam_kg_s.total_cmp(&b.steam_kg_s)) {
        chart(&format!("{tag}-plume-profile.png"), &format!("LIVE CYCLE {tag}: THE STEAM'S PLUME AT THE END, X = HEIGHT OVER THE SEA M"), &[
            ("RADIUS M", [200, 170, 120], r.path.iter().map(|p| (p[2].max(0.0), p[3])).collect()),
            ("RISE M/S X10", [120, 200, 230], r.path.iter().map(|p| (p[2].max(0.0), p[4] * 10.0)).collect()),
            ("TEMPERATURE C", [230, 120, 100], r.path.iter().map(|p| (p[2].max(0.0), p[5] - 273.15)).collect()),
            ("LIQUID G/KG X10", [230, 230, 220], r.path.iter().map(|p| (p[2].max(0.0), p[7] * 1.0e4)).collect()),
            ("DOWNWIND M", [150, 230, 150], r.path.iter().map(|p| (p[2].max(0.0), p[1])).collect()),
        ]);
    }
    // the charts
    let col = |f: &dyn Fn(&(f64, Measure, Heat, Plume)) -> f64| rows.iter().map(|r| (r.0, f(r))).collect::<Vec<_>>();
    chart(&format!("{tag}-water.png"), &format!("LIVE CYCLE {tag}: WATER KG, CUMULATIVE"), &[
        ("STEAM MADE", [230, 230, 220], col(&|r| r.1.steam_made_kg)),
        ("STEAM OUT OF THE WATER", [230, 120, 90], col(&|r| r.1.steam_out_kg)),
        ("RECONDENSED IN THE WATER", [160, 160, 160], col(&|r| r.1.steam_recondensed_kg)),
        ("TRAPPED UNDER ROCK", [230, 60, 200], col(&|r| r.1.steam_trapped_kg)),
        ("TO THE WEATHER", [120, 200, 120], col(&|r| r.1.to_weather_kg)),
        ("RAINED ON REGION", [90, 150, 230], col(&|r| r.1.plume_rain_region_kg)),
        ("RAINED BEYOND", [60, 90, 170], col(&|r| r.1.plume_rain_beyond_kg)),
        ("MIST SETTLED BACK", [200, 160, 220], col(&|r| r.1.mist_back_kg)),
        ("RAIN SOAKED IN", [200, 150, 90], col(&|r| r.1.rain_soaked_kg)),
    ]);
    chart(&format!("{tag}-heat.png"), &format!("LIVE CYCLE {tag}: THE LAVA'S HEAT BY PATH, J"), &[
        ("TO THE WATER", [90, 150, 230], col(&|r| r.2.to_water_j)),
        ("TO THE ROCK", [160, 130, 100], col(&|r| r.2.ground_j)),
        ("RADIATED", [230, 200, 120], col(&|r| r.2.radiated_j)),
        ("TO THE AIR", [200, 120, 120], col(&|r| r.2.convected_j)),
        ("SET", [150, 150, 150], col(&|r| r.2.lava_set_j)),
    ]);
    chart(&format!("{tag}-land.png"), &format!("LIVE CYCLE {tag}: NEW LAND M2, HYALOCLASTITE T"), &[
        ("NEW LAND M2", [200, 170, 120], col(&|r| r.1.new_land_m2)),
        ("HYALOCLASTITE T X10", [120, 200, 200], col(&|r| r.1.set_kg[2] / 100.0)),
        ("PLUME MIST TOP M X10", [230, 230, 220], col(&|r| r.3.top_mist_m * 10.0)),
    ]);
    assert!(first_off.is_none(), "{first_off:?}");
}

/// LIVE CYCLE v2: the box's air alone against a buoyant plume's rise. A steady source of heat (`PL_Q` W, the entry's own: main8 put 4.8e7 W
/// into the air) and steam (`PL_V` kg/s at its boil) at the floor of a box of air standing in a stable layered air (the main runs' own: 291.4 K
/// at the sea, -6.33 K/km, 80 % humid: N 0.0169 /s at this world's g) in a wind (`PL_WIND` m/s east); the plume's top (the highest layer
/// holding 1 % of the most excess water any layer holds) every minute, against Briggs' calm and bent-over rise for the same F and N. Knobs:
/// `PL_N` gas cells a side, `PL_H` their size (m), `PL_TOP` the box's height (m), `PL_CALM`, `PL_KT`, `PL_ENTRAIN`, `PL_ITERS` (the gas's
/// calming, background mixing, entrainment, pressure iterations), `PL_S` seconds, `PL_SRC` source cells a side.
#[test]
#[ignore]
fn probe_plume_alone() {
    use crate::world::liquid::{gas, props, Region};
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
    let s = crate::world::settings::Settings::of(22);
    let amb = Ambient::of_world(&s, true);
    let (n, gh, top) = (env("PL_N", 12.0) as usize, env("PL_H", 8.0), env("PL_TOP", 480.0));
    let gz = (top / gh).ceil() as usize;
    let region = Region { x0: 0.0, y0: 0.0, z0: 0.0, h: gh, n: [n, n, 1] };
    let mut l = Liquids::new(region, amb, crate::world::liquid::props::Melt::of_oxides(crate::world::chem::tube::reference_oxides(), 2800.0));
    l.gas.configure(&region, 1, gz);
    let g = &mut l.gas;
    g.calm = env("PL_CALM", g.calm);
    g.k_turb = env("PL_KT", g.k_turb);
    g.entrain = env("PL_ENTRAIN", g.entrain);
    g.iters = env("PL_ITERS", g.iters as f64) as usize;
    g.open_sides = env("PL_OPEN", 0.0) > 0.0;
    let (t0, lapse, rh) = (291.4, -6.33e-3, 0.8);
    let prof_t: Vec<f32> = (0..gz).map(|k| (t0 + lapse * (k as f64 + 0.5) * gh) as f32).collect();
    let prof_q: Vec<f64> = prof_t.iter().map(|&t| rh * props::p_sat(f64::from(t)) * props::M_WATER / (props::R_GAS * f64::from(t))).collect();
    for c in 0..g.t.len() {
        g.t[c] = prof_t[c / (n * n)];
    }
    g.amb_t = Some(prof_t.clone());
    g.amb_vap = Some(prof_q);
    g.wind = [env("PL_WIND", 1.63), 0.0];
    // LIVE CYCLE v4: `PL_MTT=1`: the steam as a moist plume of its own (`Gas::mtt`)
    if env("PL_MTT", 0.0) > 0.0 {
        g.mtt = Some(gas::Mtt { alpha_s: env("PL_AS", gas::MTT_ALPHA), alpha_v: env("PL_AV", gas::MTT_ALPHA_WIND), sea_z: 0.0 });
    }
    let (q_w, v_kg) = (env("PL_Q", 4.8e7), env("PL_V", 470.0));
    let src = env("PL_SRC", 2.0) as usize;
    let c0 = n / 2 - src / 2;
    let srcs: Vec<usize> = (0..src).flat_map(|j| (0..src).map(move |i| (c0 + j) * n + c0 + i)).collect();
    let t_sat = props::t_sat(amb.p_pa);
    let dt = env("PL_DT", 0.5);
    let secs = env("PL_S", 900.0);
    let n2 = amb.g / t0 * (lapse + amb.g / props::CP_AIR);
    let rho = amb.air_density(t0);
    let f = amb.g * q_w / (rho * props::CP_AIR * t0);
    let nn = n2.sqrt();
    let u = env("PL_WIND", 1.63).max(1.0e-6);
    eprintln!(
        "plume alone: box {n}x{n}x{gz} cells of {gh} m ({:.0} m wide, {:.0} m high), source {src}x{src} cells; heat {q_w:.3e} W, steam {v_kg} kg/s; F {f:.1} m4/s3, N {nn:.4} /s, wind {u} m/s: Briggs calm 3.76 (F/N^3)^1/4 = {:.0} m, bent-over 2.6 (F/(u N^2))^1/3 = {:.0} m; calm {} /s, K {} m2/s, entrain {}, iters {}, open sides {}",
        n as f64 * gh, gz as f64 * gh, briggs_rise_m(f, nn), 2.6 * (f / (u * n2)).powf(1.0 / 3.0), l.gas.calm, l.gas.k_turb, l.gas.entrain, l.gas.iters, l.gas.open_sides
    );
    let steps = (secs / dt).round() as usize;
    let mut tops = Vec::new();
    for st in 1..=steps {
        let mut inj = gas::Inject::default();
        let per = 1.0 / srcs.len() as f64;
        for &c in &srcs {
            inj.vapour.push((c, (v_kg * dt * per * 1.0e6).round() as i64, t_sat));
            inj.heat.push((c, q_w * dt * per));
        }
        let open = vec![1u8; l.gas.vap.len()];
        let a = l.amb;
        let _ = l.gas.step(dt, open, inj, &a);
        let t = st as f64 * dt;
        if st == 1 {
            for r in &l.gas.mtt_last {
                eprintln!(
                    "MTT plume: steam {:.1} kg/s from {:.1} m radius; stopped rising {:.0} m downwind at {:.0} m (radius {:.0} m), top edge {:.0} m, left the box {}; at 15 m downwind 10 m up {:.1} C (in the plume {}); condensed {:.3}",
                    r.steam_kg_s, r.b0, r.end_d, r.end_z, r.end_b, r.top_edge, r.left, r.near_t - 273.15, r.near_inside, r.condensed
                );
                for p in r.path.iter().step_by((r.path.len() / 12).max(1)) {
                    eprintln!("   s {:6.0} m: downwind {:6.0}, up {:5.0}, radius {:5.1} m, rise {:5.2} m/s, {:6.2} C, vapour {:.4}, liquid {:.4}", p[0], p[1], p[2], p[3], p[4], p[5] - 273.15, p[6], p[7]);
                }
            }
        }
        if (t % 60.0).abs() < 1.0e-9 {
            // per layer: excess water (vapour + mist), its warmest excess, fastest rise
            let g = &l.gas;
            let mut layer_w = vec![0.0f64; gz];
            let mut layer_dt = vec![0.0f64; gz];
            let mut layer_wmax = vec![0.0f64; gz];
            for k in 0..gz {
                for c in k * n * n..(k + 1) * n * n {
                    layer_w[k] += (g.vap[c] + g.mist[c]) as f64 * 1.0e-6;
                    layer_dt[k] = layer_dt[k].max(f64::from(g.t[c] - prof_t[k]));
                    let (i, j) = ((c - k * n * n) % n, (c - k * n * n) / n);
                    layer_wmax[k] = layer_wmax[k].max(0.5 * f64::from(g.w[(k * n + j) * n + i] + g.w[((k + 1) * n + j) * n + i]));
                }
            }
            let mx = layer_w.iter().cloned().fold(0.0, f64::max);
            let top_w = (0..gz).filter(|&k| layer_w[k] >= 0.01 * mx).max().map_or(0.0, |k| (k as f64 + 0.5) * gh);
            let top_t = (0..gz).filter(|&k| layer_dt[k] >= 0.1).max().map_or(0.0, |k| (k as f64 + 0.5) * gh);
            let wmax = layer_wmax.iter().cloned().fold(0.0, f64::max);
            eprintln!("t {t:4.0} s: top of the water {top_w:.0} m, of 0.1 K warmth {top_t:.0} m; fastest rise {wmax:.2} m/s; escaped {:.1} t; mist {:.1} t", g.escaped_mg as f64 * 1e-9, g.totals_mg().1 as f64 * 1e-9);
            tops.push(top_w);
        }
    }
    let half = &tops[tops.len() / 2..];
    eprintln!("PLUME mean top over the second half {:.0} m", half.iter().sum::<f64>() / half.len().max(1) as f64);
}

/// LIVE CYCLE v4: how wide a bench stands on its foundation (`cycle::bench_fs`): a bench of the island's coherent lava `t` m thick over sea level and
/// `b` m wide (seaward of the old coast), standing on the delta's clasts (from the sea's floor at -40 m to sea level), whose front falls at the
/// clasts' repose to the sea floor. Prints the least factor of safety and the widest bench that stands for each thickness, against Mattox &
/// Mangan 1997's benches ("extended up to ~200 m along the coastline and ~40 m seaward", "a 1- to 10-m-high scarp") and the dated collapses
/// (cycle4-bench-collapse.md). Asserts nothing.
#[test]
#[ignore]
fn probe_bench_strength() {
    use crate::world::cycle::{bench_fs, BenchGround, SecCell};
    use crate::world::mechanics::{collapse::Params, Props};
    let mk = mk22();
    let (cx, cy0) = STEEP_AT;
    let ci = mk.column_of(cx, cy0).expect("the site's column");
    let comp = {
        use crate::world::makeup::Source as CSource;
        let col = &mk.strata.cols[ci as usize];
        (0..col.beds.len()).rev().find_map(|bi| mk.comps.iter().find(|c| matches!(c.source, CSource::Bed(x, y) if x == ci && usize::from(y) == bi) && c.name.contains("awaiit")).cloned())
    }
    .expect("the island's hawaiite");
    let h = 2.0;
    let rm = Props::of(&comp).rock_mass(Params::new(h, 9.80665).gsi, 0.0);
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
    // `CY_COH`: the rock mass's cohesion scaled (1: Hoek-Brown at GSI 65); `CY_FLOOR`: the sea floor (m)
    let gr = BenchGround {
        h,
        z0: env("CY_FLOOR", -40.0),
        rho_s: comp.density,
        rho_w: 1028.1,
        rho_l: 2815.0,
        packing: crate::world::liquid::props::CLAST_PACKING,
        g: 9.80665,
        tan_loose: crate::world::liquid::props::CLAST_REPOSE_DEG.to_radians().tan(),
        c_rock: rm.cohesion * env("CY_COH", 1.0),
        tan_rock: rm.friction_deg.to_radians().tan(),
        cracked: env("CY_CRACK", 1.0) > 0.0,
        notches: false,
    };
    // `CY_PHI`: the foundation's friction angle (deg; the clasts' repose by default); `CY_LAVA`: liquid lava standing in the bench's top m (a crack's)
    let gr = BenchGround { tan_loose: env("CY_PHI", crate::world::liquid::props::CLAST_REPOSE_DEG).to_radians().tan(), ..gr };
    let lava_m = env("CY_LAVA", 0.0);
    eprintln!("cracked {}, foundation friction {:.1} deg, lava in the bench's top {lava_m} m", gr.cracked, gr.tan_loose.atan().to_degrees());
    eprintln!("the bench's rock: {} ({:.0} kg/m3): Hoek-Brown at GSI {}: cohesion {:.3e} Pa, friction {:.1} deg, tensile {:.3e} Pa; clasts at {} deg, packing {}", comp.name, comp.density, Params::new(h, 9.80665).gsi, gr.c_rock, rm.friction_deg, rm.sigma_t, crate::world::liquid::props::CLAST_REPOSE_DEG, gr.packing);
    let nz = ((-gr.z0 + 20.0) / h) as usize;
    let col = |top: f64, kind: SecCell, under: SecCell, split: f64| -> Vec<SecCell> {
        (0..nz)
            .map(|k| {
                let zc = gr.z0 + (k as f64 + 0.5) * h;
                let zb = gr.z0 + k as f64 * h;
                if zb >= top {
                    SecCell::Open
                } else if zb + h > top && kind == SecCell::Loose {
                    // the foreset's top cell: its share of the clasts (the surface at the repose, not stepped by whole cells)
                    SecCell::Floor { share: (top - zb) / h, clasts: 1.0 }
                } else if zc > top {
                    SecCell::Open
                } else if kind == SecCell::Coherent && zc > top - lava_m {
                    SecCell::Lava { share: 1.0 }
                } else if zc > split {
                    kind
                } else {
                    under
                }
            })
            .collect()
    };
    for t in [2.0, 4.0, 6.0, 8.0, 10.0, 14.0] {
        let mut line = format!("bench {t:>4} m thick over the sea:");
        let mut widest = None;
        for nb in 1..=60usize {
            // the bench (coherent over the clasts) for nb columns, then the old coast (the island's rock) inland
            let back: Vec<Vec<SecCell>> = (0..nb + 24).map(|m| if m < nb { col(t, SecCell::Coherent, SecCell::Loose, 0.0) } else { col(t, SecCell::Old, SecCell::Old, 0.0) }).collect();
            // the foreset: the clasts' surface at their repose from sea level at the edge down to the floor
            let front: Vec<Vec<SecCell>> = (1..64).map(|n| col(-(n as f64) * h * gr.tan_loose, SecCell::Loose, SecCell::Loose, gr.z0)).collect();
            let r = bench_fs(&back, &front, &gr);
            if let Some((fs, l, dip, _)) = r {
                if nb % 5 == 0 || nb == 1 {
                    line.push_str(&format!(" {:.0} m: FS {fs:.2} (back {:.0} m, {dip:.0} deg);", nb as f64 * h, l as f64 * h));
                }
                if fs >= 1.0 {
                    widest = Some(nb as f64 * h);
                } else if widest.is_some() || nb == 1 {
                    break;
                }
            }
        }
        eprintln!("{line}\n   the widest bench that stands: {:?} m", widest);
    }
}

/// LIVE CYCLE v7 (`Cycle::bench_phi_deg`, off): the foundation's friction angle decides a front at 25 deg. At the clasts' dry repose (35 deg) a cracked bench on a
/// 25 deg front stands at tan 35 / tan 25 = 1.50 (the v6 bench's least FS, 1.502, every front standing); at the field's 20 deg failure slope of Hawaii's
/// submarine deltas (Soule, Zoeller & Parcheta 2021, p. 12: "slightly oversteepened slopes (~20 deg) ... evolved towards ... ~15 deg") it fails, at tan 20 / tan 25 = 0.78.
/// With the knob off the default friction is the repose.
#[test]
fn a_foundations_friction_decides_a_front_at_25_degrees() {
    use crate::world::cycle::{bench_fs, BenchGround, SecCell};
    let gr = |phi: f64| BenchGround { h: 2.0, z0: -40.0, rho_s: 2700.0, rho_w: 1028.0, rho_l: 2815.0, packing: 0.603, g: 9.81, tan_loose: phi.to_radians().tan(), c_rock: 1.0e7, tan_rock: 0.85, cracked: true, notches: false };
    let g35 = gr(35.0);
    let nz = 30usize;
    let col = |top: f64, bench: f64| -> Vec<SecCell> {
        (0..nz)
            .map(|k| {
                let zb = g35.z0 + k as f64 * g35.h;
                if zb >= top {
                    SecCell::Open
                } else if zb + g35.h > top && top <= 0.0 {
                    SecCell::Floor { share: (top - zb) / g35.h, clasts: 1.0 }
                } else if zb >= bench {
                    SecCell::Open
                } else if zb >= 0.0 {
                    SecCell::Coherent
                } else {
                    SecCell::Loose
                }
            })
            .collect()
    };
    let t25 = 25f64.to_radians().tan();
    let front: Vec<Vec<SecCell>> = (1..40).map(|n| col(-(n as f64) * g35.h * t25, 0.0)).collect();
    let back: Vec<Vec<SecCell>> = (0..10).map(|_| col(6.0, 6.0)).collect();
    let fs35 = bench_fs(&back, &front, &g35).expect("a wedge").0;
    let fs20 = bench_fs(&back, &front, &gr(20.0)).expect("a wedge").0;
    eprintln!("a 6 m bench on a 25 deg front: friction 35 deg FS {fs35:.3}, 20 deg FS {fs20:.3}");
    assert!((fs35 - 35f64.to_radians().tan() / t25).abs() < 0.05, "the repose's FS is tan 35 / tan 25: {fs35}");
    assert!(fs20 < 0.9, "at the field's 20 deg the same front fails: {fs20}");
    // the knob is off by default and the repose is the foundation
    let st = site(small_v4(240.0));
    assert!(st.cy.bench_phi_deg.is_none() && !st.cy.bench_floors, "off by default");
    assert!((st.cy.bench_ground().tan_loose - 35f64.to_radians().tan()).abs() < 1e-12, "the dry repose by default");
}

/// LIVE CYCLE v4 (`cycle::bench_fs`): a cracked bench on cohesionless clasts at their repose stands at a factor of safety of tan(phi) / tan(slope)
/// (1 at the repose: Lee et al. 1994's "tan α = tan φ"); lava standing in its crack pushes it under 1; a whole bench held by the rock mass's
/// cohesion stands far over 1; a flatter front stands.
#[test]
fn a_bench_on_its_clasts_fails_by_the_lava_in_its_cracks() {
    use crate::world::cycle::{bench_fs, BenchGround, SecCell};
    let tan35 = 35f64.to_radians().tan();
    let gr = BenchGround { h: 2.0, z0: -40.0, rho_s: 2700.0, rho_w: 1028.0, rho_l: 2815.0, packing: 0.603, g: 9.81, tan_loose: tan35, c_rock: 1.0e7, tan_rock: 0.85, cracked: true, notches: false };
    let nz = 30usize;
    let col = |top: f64, bench: f64, lava: f64| -> Vec<SecCell> {
        (0..nz)
            .map(|k| {
                let zb = gr.z0 + k as f64 * gr.h;
                if zb >= top {
                    SecCell::Open
                } else if zb + gr.h > top && top <= 0.0 {
                    SecCell::Floor { share: (top - zb) / gr.h, clasts: 1.0 }
                } else if zb >= bench - lava && zb < bench {
                    SecCell::Lava { share: 1.0 }
                } else if zb >= 0.0 {
                    SecCell::Coherent
                } else {
                    SecCell::Loose
                }
            })
            .collect()
    };
    let front = |slope: f64| -> Vec<Vec<SecCell>> { (1..40).map(|n| col(-(n as f64) * gr.h * slope, 0.0, 0.0)).collect() };
    let back = |lava: f64| -> Vec<Vec<SecCell>> { (0..10).map(|_| col(6.0, 6.0, lava)).collect() };
    let dry = bench_fs(&back(0.0), &front(tan35), &gr).expect("a wedge").0;
    let wet = bench_fs(&back(2.0), &front(tan35), &gr).expect("a wedge").0;
    let flat = bench_fs(&back(0.0), &front(25f64.to_radians().tan()), &gr).expect("a wedge").0;
    let whole = bench_fs(&back(0.0), &front(tan35), &BenchGround { cracked: false, ..gr }).expect("a wedge").0;
    eprintln!("a 6 m bench on clasts at 35 deg: cracked {dry:.4}, 2 m of lava in the crack {wet:.3}, the front at 25 deg {flat:.3}, whole {whole:.1}");
    assert!((dry - 1.0).abs() < 0.02, "at the repose the cracked bench stands at 1: {dry}");
    assert!(wet < 0.9, "lava in the crack pushes it over: {wet}");
    assert!(flat > 1.2, "a flatter front holds it: {flat}");
    assert!(whole > 10.0, "a whole bench is held by its rock: {whole}");
}


/// LIVE CYCLE v4: what tops each column of the small v4 site after `CY_S` s (default 240): the island, the lava's coherent rock, its hyaloclastite,
/// a set floor, liquid lava; and how many coherent-topped columns stand a cell or more over a neighbour. Asserts nothing.
#[test]
#[ignore]
fn probe_bench_geometry() {
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
    let s = env("CY_S", 240.0);
    let mut st = site(small_v4(s));
    for _ in 0..s as usize {
        st.cy.tick(1.0);
    }
    let l = &st.cy.w.l;
    let [nx, ny, nz] = l.region.n;
    let h = l.region.h;
    let z0 = l.region.z0;
    let mut tops = std::collections::BTreeMap::<&str, usize>::new();
    let mut made = std::collections::BTreeMap::<String, (usize, usize, f64)>::new();
    let mut surf = vec![f64::NEG_INFINITY; nx * ny];
    let mut coh = vec![false; nx * ny];
    let mut floors = std::collections::BTreeMap::<String, usize>::new();
    for j in 0..ny {
        for i in 0..nx {
            let c = j * nx + i;
            let mut first: Option<&str> = None;
            for k in (0..nz).rev() {
                let idx = l.cell(i, j, k);
                let z = z0 + (k as f64 + 0.5) * h;
                if let Some(m) = l.made.get(&idx) {
                    let e = made.entry(format!("{m:?}")).or_insert((0, 0, 0.0));
                    e.0 += 1;
                    if z > 0.0 {
                        e.1 += 1;
                    }
                    e.2 += z;
                }
                let what = if l.solid[idx] != 0 {
                    match l.made.get(&idx) {
                        Some(crate::world::liquid::Set::Hyaloclastite) => "hyaloclastite",
                        Some(_) => "coherent",
                        None => "island",
                    }
                } else if l.grams(i, j, k).1 > 0 {
                    "liquid lava"
                } else if l.frozen_g(i, j, k) > 0 {
                    "set floor"
                } else {
                    continue;
                };
                if first.is_none() {
                    first = Some(what);
                    surf[c] = z0 + (k as f64 + 1.0) * h;
                }
                if what == "set floor" {
                    let (vf, cl) = l.floor_of(i, j, k);
                    let key = format!("floor z{:+.0} share {:.1} clasts {:.1}{}", z0 + k as f64 * h, (vf / h.powi(3)).min(1.0), cl, if first == Some("liquid lava") { " under lava" } else { "" });
                    *floors.entry(key).or_default() += 1;
                }
                if what != "liquid lava" {
                    coh[c] = what == "coherent";
                    *tops.entry(what).or_default() += 1;
                    break;
                }
            }
        }
    }
    let mut steps = 0;
    for j in 0..ny {
        for i in 0..nx {
            if !coh[j * nx + i] {
                continue;
            }
            for (a, b) in [(i as i64 + 1, j as i64), (i as i64 - 1, j as i64), (i as i64, j as i64 + 1), (i as i64, j as i64 - 1)] {
                if a >= 0 && b >= 0 && (a as usize) < nx && (b as usize) < ny && surf[j * nx + i] - surf[b as usize * nx + a as usize] >= h - 1e-9 {
                    steps += 1;
                }
            }
        }
    }
    eprintln!("after {s} s: the highest rock or floor under any liquid, by column: {tops:?}; coherent-topped edges a cell or more over a neighbour {steps}");
    for (m, (n, over, zs)) in &made {
        eprintln!("  made {m}: {n} cells, {over} over the sea, mean height {:.1} m", zs / *n as f64);
    }
    for (f, n) in &floors {
        eprintln!("  {f}: {n} columns");
    }
}

/// LIVE CYCLE v4 (`Cycle::bench_check`, live): a bench of the lava's rock built by hand over a face of its clasts steeper than their repose, a
/// lava stream over it, at the small v4 site: the wedge fails (Hoek & Bray's cracked bench, `bench_fs`), its rock turns to rubble, the stream
/// pours down the new front and meets the sea (a tephra jet, Mattox & Mangan's ~0.15 water/melt), and every book of `v3_books` stays exact
/// through the ticks after.
#[test]
fn a_bench_over_a_steep_clast_face_collapses_and_its_stream_bursts() {
    use crate::world::liquid::{Kind, Set};
    let mut st = site(small_v4(240.0));
    for _ in 0..5 {
        st.cy.tick(1.0);
    }
    let (r, z0) = (st.cy.w.l.region, st.cy.w.l.region.z0);
    let [nx, ny, nz] = r.n;
    let h = r.h;
    let k_sea = (-z0 / h).round() as usize;
    // a sea column well away from the walls: island rock under three or more cells of sea, its four neighbours too, no lava in it
    let floor_k = |l: &crate::world::liquid::Liquids, i: usize, j: usize| -> Option<usize> { (0..nz).rev().find(|&k| l.solid[l.cell(i, j, k)] != 0) };
    let l = &st.cy.w.l;
    let mut pick = None;
    'find: for j in 3..ny - 3 {
        for i in 3..nx - 3 {
            let Some(kf) = floor_k(l, i, j) else { continue };
            if kf + 4 > k_sea || l.made.contains_key(&l.cell(i, j, kf)) {
                continue;
            }
            let ok = [(i + 1, j), (i - 1, j), (i, j + 1), (i, j - 1)].iter().all(|&(a, b)| floor_k(l, a, b).is_some_and(|k| k + 4 <= k_sea))
                && (0..nz).all(|k| l.lava_g_at(i, j, k) == (0, 0));
            if ok {
                pick = Some((i, j, kf));
                break 'find;
            }
        }
    }
    let (i, j, kf) = pick.expect("a sea column with deep neighbours");
    // the face: the clasts' rock from the floor to the sea's level; the bench's rock over it, a cell over the sea; a stream of lava on it
    for k in kf + 1..k_sea {
        assert!(st.cy.w.l.place_rock(i, j, k, Set::Hyaloclastite), "clast rock at {k}");
    }
    assert!(st.cy.w.l.place_rock(i, j, k_sea, Set::Crystalline), "the bench's rock");
    let at = [r.x0 + (i as f64 + 0.5) * h, r.y0 + (j as f64 + 0.5) * h, z0 + (k_sea as f64 + 1.5) * h];
    let g = st.cy.w.l.add(at, Kind::Lava, 0.3 * st.cy.w.l.melt.density * h * h * h, 1140.0 + 273.15);
    assert!(g > 0, "the stream");
    let before = st.cy.w.l.ledger;
    st.cy.bench_check();
    let sh = &st.cy.shore;
    eprintln!("bench at ({i}, {j}) over a clast face from {kf} to {k_sea}: least FS {:.3}, {} wedges; {} collapses, {} explosions", sh.fs_min, sh.wedges, sh.benches.len(), sh.explosions.len());
    for b in &sh.benches {
        eprintln!("  {b:?}");
    }
    for e in &sh.explosions {
        eprintln!("  {e:?}");
    }
    assert!(sh.fs_min < 1.0, "the wedge over the steep face fails");
    assert_eq!(sh.benches.iter().map(|b| b.coherent).sum::<usize>(), 1, "the bench's rock fell");
    assert_eq!(st.cy.w.l.made.get(&st.cy.w.l.cell(i, j, k_sea)), Some(&Set::Hyaloclastite), "to rubble");
    let jet = sh.explosions.iter().find(|e| e.kind == 0).expect("the stream met the sea");
    assert!(jet.steam_kg > 0.0 && (jet.steam_kg * 1000.0 - (0.15 * g as f64).floor()).abs() <= 1.0, "it boiled ~0.15 of its mass: {} kg of {} kg", jet.steam_kg, g as f64 / 1000.0);
    assert_eq!(st.cy.w.l.ledger.granulated_g - before.granulated_g, g, "the stream broke whole to tephra");
    for s in 0..5 {
        st.cy.tick(1.0);
        if let Err(e) = v3_books(&st.cy) {
            panic!("tick {s} after the collapse: {e}");
        }
    }
}

/// LIVE CYCLE v5, the lens: why no fresh lens forms on land this young and this narrow. A strip of new land of width L between the sea and the old coast, recharged
/// by rain W through rock of hydraulic conductivity K, holds a water table h over the sea of at most h_max = L sqrt(W / (K (alpha + 1))) (Dupuit flow with the
/// Ghyben-Herzberg interface at alpha = 40 h: q = K (alpha + 1) h dh/dx, q = W (L - x), the sea at x = 0, h = 0), and a fresh lens (alpha + 1) h_max thick. K: Jefferson,
/// Grant & Rose / Deschutes basalt "3 x 10^-4 <= K <= 1 x 10^-2 m/s" and "of the order of 10^-3 m/s" (groundwater-A-permeability.md); recharge "about 10 to 50
/// percent of the rainfall" (USGS FS126, groundwater-D-recharge.md); the rain itself, 1-2 m/yr, is a judgment (no rain gauge at the site was fetched; the weather lane's
/// rain over the 128 m box is 0.2 mm in 2 h). The delta's width: the new land is 15-50 m wide at 600 s and 128 m at the box's scale.
#[test]
fn a_young_coast_strip_holds_a_lens_of_a_cell_or_less() {
    let yr = 365.25 * 86400.0;
    let lens = |l: f64, k: f64, rain_m_yr: f64, recharge: f64| {
        let w = rain_m_yr * recharge / yr;
        (40.0 + 1.0) * l * (w / (k * 41.0)).sqrt()
    };
    for (l, k, rain, rch) in [(15.0, 1e-3, 2.0, 0.5), (50.0, 1e-3, 2.0, 0.5), (50.0, 3e-4, 2.0, 0.5), (128.0, 1e-3, 2.0, 0.5), (128.0, 3e-4, 2.0, 0.5), (500.0, 1e-3, 2.0, 0.5)] {
        eprintln!("L {l:>5.0} m, K {k:.0e} m/s, rain {rain} m/yr x {rch}: lens {:.2} m (table {:.1} cm over the sea)", lens(l, k, rain, rch), lens(l, k, rain, rch) / 41.0 * 100.0);
    }
    // the delta strip's widths at K of the order of 1e-3 m/s: the lens is under two cells (4 m) and under the 2 m cell the box resolves it at up to 50 m
    assert!(lens(15.0, 1e-3, 2.0, 0.5) < 2.0, "15 m strip");
    assert!(lens(50.0, 1e-3, 2.0, 0.5) < 4.0, "50 m strip");
    // and it grows with the width and falls with the conductivity
    assert!(lens(128.0, 1e-3, 2.0, 0.5) > lens(50.0, 1e-3, 2.0, 0.5));
    assert!(lens(50.0, 1e-2, 2.0, 0.5) < lens(50.0, 1e-3, 2.0, 0.5));
}

/// LIVE CYCLE v5: the hydrolysis equilibrium MgCl2 + H2O = MgO + 2 HCl from NIST's data (cycle5-hcl-thermo.md): steam at 1 atm and its boil holds HCl/H2O of
/// 2.4e-4 (Edmonds & Gerlach's plumes: 3.3e-4 mean, 5.8e-5 to 3.8e-4 by day), rising steeply with temperature.
#[test]
fn the_hcl_equilibrium_of_boiling_steam_is_the_plumes() {
    use crate::world::liquid::props::hcl_equilibrium;
    let x100 = hcl_equilibrium(373.15, 101_325.0);
    assert!((x100 - 2.434125e-4).abs() < 1.0e-6, "{x100}");
    assert!(x100 > 5.8e-5 && x100 < 3.8e-4, "inside the plumes' daily range");
    assert!(hcl_equilibrium(393.15, 101_325.0) > 2.0 * x100 && hcl_equilibrium(413.15, 101_325.0) > hcl_equilibrium(393.15, 101_325.0));
}

/// LIVE CYCLE v8 (`Cycle::bench_sheets`, `SecCell::Sheet`): a sheet of coherent lava thinner than the cell, over clasts, is a bench: the same cracked-back wedge as a whole
/// cell of coherent rock gives (stands at tan 35 / tan 25 over a 25 deg front, fails at the field's 20 deg), and a notch the waves cut in the clasts under its toe
/// (`BenchGround::notches`) loads it: the plane through the open cells holds nothing. Off, an open cell is read as before (loose rock).
#[test]
fn a_sheet_over_clasts_is_a_bench_and_a_notch_loads_it() {
    use crate::world::cycle::{bench_fs, BenchGround, SecCell};
    let gr = |phi: f64, notches: bool| BenchGround { h: 2.0, z0: -40.0, rho_s: 2700.0, rho_w: 1028.0, rho_l: 2815.0, packing: 0.603, g: 9.81, tan_loose: phi.to_radians().tan(), c_rock: 1.0e7, tan_rock: 0.85, cracked: true, notches };
    let g35 = gr(35.0, false);
    let nz = 30usize;
    // a column: clasts up to `top` (a floor of clasts under the surface cell), and over the sea (z >= 0) a sheet of 1.5 m of coherent lava if `sheet`
    let col = |top: f64, sheet: bool, notch_to: f64| -> Vec<SecCell> {
        (0..nz)
            .map(|k| {
                let zb = g35.z0 + k as f64 * g35.h;
                if sheet && zb >= 0.0 && zb < g35.h {
                    SecCell::Sheet { share: 0.75, clasts: 0.0, coh: 1.0 }
                } else if zb >= top {
                    SecCell::Open
                } else if zb + g35.h > top && top <= 0.0 {
                    SecCell::Floor { share: (top - zb) / g35.h, clasts: 1.0 }
                } else if zb >= notch_to && zb < 0.0 && notch_to < 0.0 {
                    SecCell::Open
                } else if zb >= g35.h {
                    SecCell::Open
                } else {
                    SecCell::Loose
                }
            })
            .collect()
    };
    let t25 = 25f64.to_radians().tan();
    let front: Vec<Vec<SecCell>> = (1..40).map(|n| col(-(n as f64) * g35.h * t25, false, 0.0)).collect();
    // the bench: sheet over clasts that reach the surface, ten columns back
    let back: Vec<Vec<SecCell>> = (0..10).map(|_| col(2.0, true, 0.0)).collect();
    let fs35 = bench_fs(&back, &front, &g35).expect("a wedge").0;
    let fs20 = bench_fs(&back, &front, &gr(20.0, false)).expect("a wedge").0;
    eprintln!("a 1.5 m sheet over clasts on a 25 deg front: friction 35 deg FS {fs35:.3}, 20 deg FS {fs20:.3}");
    assert!((fs35 - 35f64.to_radians().tan() / t25).abs() < 0.1, "the repose's FS is tan 35 / tan 25: {fs35}");
    assert!(fs20 < 0.9, "at the field's 20 deg the same front fails: {fs20}");
    // a notch of 6 m under the sheet at the toe (the first two columns of the bench): the open cells hold nothing
    let notched: Vec<Vec<SecCell>> = (0..10).map(|m| col(2.0, true, if m < 2 { -6.0 } else { 0.0 })).collect();
    let on = bench_fs(&notched, &front, &gr(35.0, true)).expect("a wedge").0;
    let off = bench_fs(&notched, &front, &gr(35.0, false)).expect("a wedge").0;
    eprintln!("the same bench notched 6 m under its toe: FS {on:.3} with the notch read, {off:.3} with open cells read as loose rock");
    assert!(on < fs35, "a notch loads the bench: {on} against {fs35}");
    assert!(on < off, "open cells hold nothing when the notch is read: {on} against {off}");
    // the knobs are off by default; Sunamura's law at the sourced wave height and the judged strength is inside the field's range
    let st = site(small_v4(240.0));
    assert!(st.cy.bench_sheets.is_none() && st.cy.wave_undercut.is_none(), "v8 is off by default");
    let wc = crate::world::cycle::WaveCut::standard();
    let per_month = wc.rate_m_s(1028.0, 9.81) * 30.0 * 86400.0;
    eprintln!("Sunamura's notch rate at Hs {} m, S_c {:.1e} Pa: {per_month:.2} m/month (Sertung's pyroclastic cliffs: 1.4 to 3)", wc.hs_m, wc.sc_pa);
    assert!(per_month > 1.4 && per_month < 4.0, "inside the field's range, a little over its top: {per_month}");
}

/// LIVE CYCLE v8 (`Cycle::vent_guard`): a vent cell its own set lava made rock takes no lava: v7's day-long run delivered none at its episode 8 (the cell was made rock;
/// `vent_guard` looked only for a cell full of liquid lava). The flow now breaks out through the roof, up the column to the first cell that is not rock.
#[test]
fn a_walled_vent_breaks_out_through_its_roof() {
    let mut st = site(small_v4(240.0));
    let src = st.cy.w.l.sources.iter().copied().find(|s| matches!(s.kind, crate::world::liquid::Kind::Lava)).expect("the lava vent");
    let (i, j, k) = st.cy.w.l.region.cell_of(src.at).expect("the vent is in the region");
    assert!(st.cy.w.l.place_rock(i, j, k, crate::world::liquid::Set::Crystalline), "the vent's cell is walled by set lava");
    st.cy.vent_guard();
    let to = st.cy.breakouts.last().expect("a breakout").2.expect("a cell above to break out into");
    let (_, _, k2) = st.cy.w.l.region.cell_of(to).expect("in the region");
    eprintln!("the vent walled at ({i}, {j}, {k}) broke out to {to:?} (level {k2})");
    assert!(k2 > k, "up the column");
    assert_eq!(st.cy.w.l.solid[st.cy.w.l.cell(i, j, k2)], 0, "into a cell that is not rock");
}
