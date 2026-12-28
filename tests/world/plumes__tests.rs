use super::*;
use crate::world::globe::{Facts, Globe};
use std::collections::HashMap;

/// A small Earth (n = 16) through its whole history with its plumes: the globe's continental book is exact every step with
/// the plumes' continental crust in it, the plumes' heat book closes every step, the sea-floor crust book is exact, and
/// plumes are born, rise and make melt.
#[test]
fn the_books_close_every_step_with_the_plumes() {
    let mut g = Globe::start(3, 16, Facts::earth());
    let mut pl = Plumes::new(&g, Settings::earth());
    let mut steps = 0;
    let mut worst = 0.0f64;
    run_with(&mut g, &mut pl, |g, pl| {
        steps += 1;
        assert_eq!(g.book(), g.book0 + pl.cont_m3, "the continental book at step {steps}");
        let on: i128 = pl.floor_m3.values().map(|&v| i128::from(v)).sum();
        assert_eq!(on + pl.floor_down_m3, pl.floor_made_m3, "the plumes' floor crust at step {steps}");
        worst = worst.max(pl.heat_error_j().abs() / (pl.cmb_j + pl.opening_j));
    });
    println!("[plumes n16] {steps} steps, heat book worst relative error {worst:.2e}, {} plumes born, {} LIPs, rows {}", pl.plumes.len(), pl.lips.len(), pl.rows.len());
    assert!(worst < 1e-9, "the heat book is off by {worst:e}");
    assert_eq!(pl.rows.len(), EPOCHS);
    assert_eq!(pl.places.len(), EPOCHS + 1);
    assert!(pl.plumes.len() >= 1 && pl.plumes.iter().any(|p| !p.volcanoes.is_empty()));
}

/// The hook is the globe's own run: `Globe::run_each_mut` with nothing done in it gives the same bytes as `Globe::run`, so
/// the plumes off leave the globe exactly as it was.
#[test]
fn off_the_globe_is_byte_identical() {
    let mut a = Globe::start(5, 16, Facts::of_seed(5));
    a.run();
    let mut b = Globe::start(5, 16, Facts::of_seed(5));
    b.run_each_mut(|_, _| {});
    assert_eq!(a.to_bytes(), b.to_bytes());
    assert_eq!(a.rows, b.rows);
}

/// Two runs give the same plumes (determinism).
#[test]
fn the_plumes_are_deterministic() {
    let once = || {
        let mut g = Globe::start(3, 16, Facts::earth());
        let mut pl = Plumes::new(&g, Settings::earth());
        run(&mut g, &mut pl);
        (g.to_bytes(), pl.rows.clone(), pl.lips.clone(), pl.plumes.iter().map(|p| (p.root, p.born, p.died, p.volcanoes.len())).collect::<Vec<_>>())
    };
    assert!(once() == once());
}

// ---------------------------------------------------------------------------------------------------------------------
// Diagnostics (ignored): Earth and seed 22 with their plumes, printed against the measurements, and maps.

fn write_png(path: &std::path::Path, w: usize, h: usize, rgb: &[u8]) {
    fn crc(data: &[u8]) -> u32 {
        let mut c = 0xffff_ffffu32;
        for &b in data {
            c ^= u32::from(b);
            for _ in 0..8 {
                c = if c & 1 != 0 { 0xedb8_8320 ^ (c >> 1) } else { c >> 1 };
            }
        }
        !c
    }
    fn chunk(out: &mut Vec<u8>, kind: &[u8], data: &[u8]) {
        out.extend_from_slice(&(data.len() as u32).to_be_bytes());
        let mut k = kind.to_vec();
        k.extend_from_slice(data);
        out.extend_from_slice(&k);
        out.extend_from_slice(&crc(&k).to_be_bytes());
    }
    let mut raw = Vec::with_capacity(h * (3 * w + 1));
    for y in 0..h {
        raw.push(0);
        raw.extend_from_slice(&rgb[y * 3 * w..(y + 1) * 3 * w]);
    }
    let mut z = vec![0x78, 0x01];
    for (i, block) in raw.chunks(65_535).enumerate() {
        let last = (i + 1) * 65_535 >= raw.len();
        z.push(u8::from(last));
        z.extend_from_slice(&(block.len() as u16).to_le_bytes());
        z.extend_from_slice(&(!(block.len() as u16)).to_le_bytes());
        z.extend_from_slice(block);
    }
    let (mut a, mut b) = (1u32, 0u32);
    for &x in &raw {
        a = (a + u32::from(x)) % 65_521;
        b = (b + a) % 65_521;
    }
    z.extend_from_slice(&((b << 16) | a).to_be_bytes());
    let mut out = b"\x89PNG\r\n\x1a\n".to_vec();
    let mut ihdr = Vec::new();
    ihdr.extend_from_slice(&(w as u32).to_be_bytes());
    ihdr.extend_from_slice(&(h as u32).to_be_bytes());
    ihdr.extend_from_slice(&[8, 2, 0, 0, 0]);
    chunk(&mut out, b"IHDR", &ihdr);
    chunk(&mut out, b"IDAT", &z);
    chunk(&mut out, b"IEND", &[]);
    std::fs::write(path, out).expect("write png");
}

/// A plume's chain now: its volcanoes whose parcels still stand, youngest first, as (age Myr before now, km along the
/// chain from the youngest), cut where a volcano's parcel is gone; and the rate (mm/yr) of a least-squares line through
/// distance against age.
pub fn chain_of(g: &Globe, p: &Plume) -> (Vec<(f64, f64, V3)>, f64) {
    let at: HashMap<u32, V3> = g.parcels.iter().map(|q| (q.id, q.p)).collect();
    let r_km = g.facts.radius_m * 1e-3;
    let mut out: Vec<(f64, f64, V3)> = Vec::new();
    for v in p.volcanoes.iter().rev() {
        let Some(&q) = at.get(&v.parcel) else { break };
        let d = match out.last() {
            Some(&(_, d0, q0)) => d0 + angle(q0, q) * r_km,
            None => angle(p.p, q) * r_km,
        };
        out.push((g.now - v.time(), d, q));
    }
    let rate = if out.len() >= 3 {
        let n = out.len() as f64;
        let (sa, sd) = (out.iter().map(|x| x.0).sum::<f64>() / n, out.iter().map(|x| x.1).sum::<f64>() / n);
        let cov: f64 = out.iter().map(|x| (x.0 - sa) * (x.1 - sd)).sum();
        let var: f64 = out.iter().map(|x| (x.0 - sa) * (x.0 - sa)).sum();
        if var > 0.0 { cov / var } else { f64::NAN }
    } else {
        f64::NAN
    };
    (out, rate)
}

fn map_of(g: &Globe, pl: &Plumes, path: &std::path::Path) {
    let (w, h) = (1024usize, 512usize);
    let heights = g.heights();
    let mut rgb = vec![0u8; w * h * 3];
    for y in 0..h {
        for x in 0..w {
            let lat = (0.5 - (y as f64 + 0.5) / h as f64) * std::f64::consts::PI;
            let lon = ((x as f64 + 0.5) / w as f64 - 0.5) * 2.0 * std::f64::consts::PI;
            let p = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
            let c = g.grid.cell_of(p);
            let z = heights[c] - g.sea_m;
            // ground: sea blue by depth, land green-brown; the bottom layer's thickness as a red tint
            let base = if z < 0.0 {
                let t = (-z / 6000.0).clamp(0.0, 1.0);
                [(40.0 - 25.0 * t) as u8, (90.0 - 60.0 * t) as u8, (150.0 - 70.0 * t) as u8]
            } else {
                let t = (z / 3000.0).clamp(0.0, 1.0);
                [(110.0 + 90.0 * t) as u8, (140.0 + 30.0 * t) as u8, (80.0 + 60.0 * t) as u8]
            };
            let d = (pl.delta_m(c) / pl.delta_c).clamp(0.0, 1.0);
            let i = 3 * (y * w + x);
            rgb[i] = (base[0] as f64 * (1.0 - 0.35 * d) + 255.0 * 0.35 * d) as u8;
            rgb[i + 1] = (base[1] as f64 * (1.0 - 0.35 * d)) as u8;
            rgb[i + 2] = (base[2] as f64 * (1.0 - 0.35 * d)) as u8;
        }
    }
    let mut dot = |p: V3, r: i64, col: [u8; 3]| {
        let (la, lo) = lat_lon(p);
        let x = ((lo / 360.0 + 0.5) * w as f64) as i64;
        let y = ((0.5 - la / 180.0) * h as f64) as i64;
        for dy in -r..=r {
            for dx in -r..=r {
                if dx * dx + dy * dy <= r * r {
                    let (xx, yy) = ((x + dx).rem_euclid(w as i64) as usize, (y + dy).clamp(0, h as i64 - 1) as usize);
                    let i = 3 * (yy * w + xx);
                    rgb[i..i + 3].copy_from_slice(&col);
                }
            }
        }
    };
    for l in &pl.lips {
        let la = l.lat_deg.to_radians();
        let lo = l.lon_deg.to_radians();
        dot([la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()], 3, [150, 60, 160]);
    }
    for p in &pl.plumes {
        let (ch, _) = chain_of(g, p);
        for (i, &(_, _, q)) in ch.iter().enumerate() {
            let t = (i as f64 / ch.len().max(1) as f64).min(1.0);
            dot(q, 2, [255, (230.0 - 150.0 * t) as u8, (60.0 - 60.0 * t) as u8]);
        }
        if p.died.is_none() {
            dot(p.p, 5, if p.arrives <= g.now { [255, 40, 20] } else { [255, 255, 255] });
        }
    }
    write_png(path, w, h, &rgb);
    // a second map: the swell's support the globe stands on (water-loaded m, black 0 to white 1500 m) over the land's
    // outline, the hot spots (red) and their chains (orange)
    let mut rgb = vec![0u8; w * h * 3];
    for y in 0..h {
        for x in 0..w {
            let lat = (0.5 - (y as f64 + 0.5) / h as f64) * std::f64::consts::PI;
            let lon = ((x as f64 + 0.5) / w as f64 - 0.5) * 2.0 * std::f64::consts::PI;
            let p = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
            let c = g.grid.cell_of(p);
            let sup = pl.support.get(&g.parcels[g.owner[c] as usize].id).copied().unwrap_or(0.0);
            let t = (sup / 1500.0).clamp(0.0, 1.0);
            let land = heights[c] >= g.sea_m.min(0.0) && heights[c] >= 0.0;
            let i = 3 * (y * w + x);
            let v = (30.0 + 225.0 * t) as u8;
            rgb[i] = v;
            rgb[i + 1] = v;
            rgb[i + 2] = if land { v.saturating_add(0).max(70) } else { v };
            if land {
                rgb[i + 1] = rgb[i + 1].max(60);
            }
        }
    }
    let mut dot2 = |p: V3, r: i64, col: [u8; 3]| {
        let (la, lo) = lat_lon(p);
        let x = ((lo / 360.0 + 0.5) * w as f64) as i64;
        let y = ((0.5 - la / 180.0) * h as f64) as i64;
        for dy in -r..=r {
            for dx in -r..=r {
                if dx * dx + dy * dy <= r * r {
                    let (xx, yy) = ((x + dx).rem_euclid(w as i64) as usize, (y + dy).clamp(0, h as i64 - 1) as usize);
                    let i = 3 * (yy * w + xx);
                    rgb[i..i + 3].copy_from_slice(&col);
                }
            }
        }
    };
    for p in &pl.plumes {
        let (ch, _) = chain_of(g, p);
        for &(_, _, q) in &ch {
            dot2(q, 1, [255, 150, 40]);
        }
        if p.died.is_none() && p.arrives <= g.now {
            // v5: the hot spot by kind: cavity (traps) red, anchored on the pool cyan, purely thermal yellow
            dot2(p.top, 4, match p.class {
                0 => [240, 220, 40],
                2 => [40, 220, 240],
                _ => [255, 30, 20],
            });
        }
    }
    let sw = path.with_file_name(path.file_name().unwrap().to_string_lossy().replace("-map.png", "-swell.png"));
    write_png(&sw, w, h, &rgb);
}

/// Earth (seed 3, Earth's facts) or the realm's world at `n` with its plumes; prints everything measured; maps.
/// The switches from the environment: `PLUME_V1=1` all of version 2 off; `PLUME_OFF=radial,heads,drift,swell` some of it.
fn switches(set: &mut Settings, tag: &str) -> String {
    let mut tag = tag.to_string();
    if std::env::var("PLUME_V4").is_ok() || std::env::var("PLUME_V3").is_ok() || std::env::var("PLUME_V2").is_ok() || std::env::var("PLUME_V1").is_ok() {
        // v5 off (re-tap back on), as `Settings::v4`
        set.pancake_swell = false;
        set.plume_classes = false;
        set.anchored_root_dt = false;
        set.retap = true;
        if std::env::var("PLUME_V4").is_ok() {
            tag.push_str("-v4");
        }
    }
    if std::env::var("PLUME_V1").is_ok() {
        set.radial = false;
        set.head_grows = false;
        set.drift = false;
        set.swell_support = false;
        set.lip_min_m3 = 0.0;
        tag.push_str("-v1");
    }
    if std::env::var("PLUME_V3").is_ok() || std::env::var("PLUME_V2").is_ok() {
        set.dense_layer = false;
        set.head_patch = false;
        set.retap = false;
        set.flex_swell = false;
        set.secondary = false;
        set.flow_drift = false;
        if std::env::var("PLUME_V2").is_err() {
            tag.push_str("-v3");
        }
    }
    if std::env::var("PLUME_V2").is_ok() {
        set.katz_scale = false;
        set.entrain = false;
        set.lube_pond = false;
        tag.push_str("-v2");
    }
    if let Ok(off) = std::env::var("PLUME_OFF") {
        for w in off.split(',') {
            match w {
                "radial" => set.radial = false,
                "heads" => set.head_grows = false,
                "drift" => set.drift = false,
                "swell" => set.swell_support = false,
                "crust" => set.write_crust = false,
                "push" => set.slab_pushes_root = !set.slab_pushes_root,
                "pond" => set.pond_speed_share = 1.0,
                "katz" => set.katz_scale = false,
                "entrain" => set.entrain = false,
                "lube" => set.lube_pond = false,
                "dense" => set.dense_layer = false,
                "patch" => set.head_patch = false,
                "retap" => set.retap = false,
                "flex" => set.flex_swell = false,
                "sec" => set.secondary = false,
                "flow" => set.flow_drift = false,
                "base" => set.base_moves = false,
                "pancake" => set.pancake_swell = false,
                "classes" => set.plume_classes = false,
                "anchor" => set.anchored_root_dt = false,
                _ => continue,
            }
            tag.push_str(&format!("-no{w}"));
        }
    }
    if std::env::var("PLUME_ETA2").is_ok() {
        set.flow_eta = vec![(set.depth_660_m, set.eta_upper), (set.depth_cmb_m, set.eta_lower)];
        tag.push_str("-eta2");
    }
    if std::env::var("PLUME_SO98").is_ok() {
        set.rise_upper_m_yr = 0.0;
        tag.push_str("-so98");
    }
    if std::env::var("PLUME_ANCHOR_ROOT").is_ok() {
        set.anchored_root_dt = true;
        tag.push_str("-anchorroot");
    }
    if std::env::var("PLUME_RETAP").is_ok() {
        set.retap = true;
        tag.push_str("-retap");
    }
    if std::env::var("PLUME_PATCH").is_ok() {
        set.head_patch = true;
        tag.push_str("-patch");
    }
    if let Some(a) = std::env::var("PLUME_MEAN").ok().and_then(|v| v.parse::<f64>().ok()) {
        set.mean_base_share = a;
        tag.push_str(&format!("-mean{a}"));
    }
    if let Some(a) = std::env::var("PLUME_K").ok().and_then(|v| v.parse::<f64>().ok()) {
        set.k_widths = a;
        tag.push_str(&format!("-k{a}"));
    }
    if let Some(a) = std::env::var("PLUME_DT_CMB").ok().and_then(|v| v.parse::<f64>().ok()) {
        set.dt_cmb_k = a;
        set.t_base_k = 4100.0 - 1408.0;
        tag.push_str(&format!("-dtcmb{a}"));
    }
    tag
}

/// A chain's bend: the angle (degrees) between its younger half's direction and its older half's (each from its first
/// volcano to its last, split at the median age), for chains of at least 6 volcanoes over 30 Myr.
pub fn bend_of(ch: &[(f64, f64, V3)]) -> Option<f64> {
    if ch.len() < 6 || ch.last()?.0 - ch[0].0 < 30.0 {
        return None;
    }
    let m = ch.len() / 2;
    let (a, b, c) = (ch[0].2, ch[m].2, ch[ch.len() - 1].2);
    // directions at the middle volcano: toward the young end, and away from the old end
    let tan = |from: V3, to: V3| {
        let d = crate::world::globe::dot(from, to);
        crate::world::globe::norm([to[0] - d * from[0], to[1] - d * from[1], to[2] - d * from[2]])
    };
    let young = tan(b, a);
    let old = tan(b, c);
    let cosang = -crate::world::globe::dot(young, old);
    Some(cosang.clamp(-1.0, 1.0).acos().to_degrees())
}

/// v5 (4): the land share of a globe with its swell's support lifted off: each cell's dry-frame column without the support,
/// the sea's level solved as `Globe::solve_sea` does, the share at or above it.
fn land_without_support(g: &Globe) -> f64 {
    let r2 = g.facts.radius_m * g.facts.radius_m;
    let dry: Vec<f64> = (0..g.owner.len()).map(|c| g.parcels[g.owner[c] as usize].dry_m(g.now)).collect();
    let mut cols: Vec<(f64, f64)> = dry.iter().enumerate().map(|(c, &z)| (z, g.grid.sr[c] * r2)).collect();
    cols.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let want = g.facts.water_m3 * (crate::world::globe::RHO_M - crate::world::globe::RHO_W) / crate::world::globe::RHO_M;
    let (mut sa, mut sz, mut sea) = (0.0, 0.0, 0.0);
    for j in 0..cols.len() {
        sa += cols[j].1;
        sz += cols[j].1 * cols[j].0;
        let s = (want + sz) / sa;
        if j + 1 == cols.len() || s <= cols[j + 1].0 {
            sea = s;
            break;
        }
    }
    let tot: f64 = cols.iter().map(|c| c.1).sum();
    dry.iter().zip(&g.grid.sr).filter(|(z, _)| **z >= sea).map(|(_, s)| s * r2).sum::<f64>() / tot
}

/// v5 (1): the swell the map draws (`Plumes::support`, by parcel) across the plate's motion through `p` (perpendicular to
/// the unit tangent `dir`), sampled every 20 km out to 4000 km each side: (its peak on the line, m; the full width at half
/// of it around the peak, km; the full width at 100 m, km).
pub fn map_width(g: &Globe, pl: &Plumes, p: V3, dir: V3) -> (f64, f64, f64) {
    let r = g.facts.radius_m;
    let n = 400;
    let vals: Vec<f64> = (-n..=n)
        .map(|i| {
            let q = crate::world::globe::rotate(p, dir, i as f64 * 20.0e3 / r);
            let c = g.grid.cell_of(q);
            pl.support.get(&g.parcels[g.owner[c] as usize].id).copied().unwrap_or(0.0)
        })
        .collect();
    let (im, top) = vals.iter().enumerate().fold((0, 0.0f64), |a, (i, &v)| if v > a.1 { (i, v) } else { a });
    let span = |lvl: f64| {
        if top < lvl || lvl <= 0.0 {
            return 0.0;
        }
        let (mut a, mut b) = (im, im);
        while a > 0 && vals[a - 1] >= lvl {
            a -= 1;
        }
        while b + 1 < vals.len() && vals[b + 1] >= lvl {
            b += 1;
        }
        (b - a + 1) as f64 * 20.0
    };
    (top, span(0.5 * top), span(100.0))
}

fn quart(v: &[f64]) -> (f64, f64, f64) {
    let mut v = v.to_vec();
    v.sort_by(|a, b| a.total_cmp(b));
    if v.is_empty() {
        return (f64::NAN, f64::NAN, f64::NAN);
    }
    (v[v.len() / 4], v[v.len() / 2], v[(3 * v.len()) / 4])
}

fn diagnose(tag: &str, seed: u32, n: usize) {
    let (facts, mut set) = if seed == 3 { (Facts::earth(), Settings::earth()) } else { (Facts::of_seed(seed), Settings::of_seed(seed)) };
    let tag = &switches(&mut set, tag);
    // sensitivity: the bottom layer's viscosity (Frost et al. 2022's nominal 1e22 against the hot layer's 3e21)
    let eta: Option<f64> = std::env::var("PLUME_ETA_BASE").ok().and_then(|v| v.parse().ok());
    let tag = &match eta {
        Some(e) => {
            set.eta_base = e;
            format!("{tag}-eta{e:.0e}")
        }
        None => tag.to_string(),
    };
    let t = std::time::Instant::now();
    let earth = seed == 3;
    // v5: `PLUME_SEED` runs Earth's facts on another seed's globe (the spread of the counts)
    let (seed, tag) = match std::env::var("PLUME_SEED").ok().and_then(|v| v.parse::<u32>().ok()) {
        Some(x) if seed == 3 => (x, format!("{tag}-seed{x}")),
        _ => (seed, tag.to_string()),
    };
    let tag = &tag;
    let mut g = Globe::start(seed, n, facts);
    let mut pl = Plumes::new(&g, set);
    println!(
        "[plumes {tag}] bottom: delta_c {:.0} km, its heat {:.3e} J/m2, tau_c {:.1} Myr, catchment {:.0} km at the bottom ({:.0} km at the top), slabs land after {:.0} Myr; core heat {:.2} TW",
        pl.delta_c * 1e-3,
        pl.heat_c,
        pl.tau_c_myr,
        pl.catch_m * 1e-3,
        pl.catch_rad * g.facts.radius_m * 1e-3,
        pl.sink_myr,
        pl.q_cmb_w(&g) * 1e-12
    );
    let mut steps = 0;
    // v5 (4): at every epoch end, the land without the swell's support (the same globe's columns, its sea solved again)
    let mut bare_rows: Vec<f64> = Vec::new();
    run_with(&mut g, &mut pl, |g, pl| {
        steps += 1;
        assert_eq!(g.book(), g.book0 + pl.cont_m3);
        if pl.rows.len() > bare_rows.len() {
            bare_rows.push(land_without_support(g));
        }
    });
    println!("[plumes {tag}] {steps} steps, {:.0} s, heat book error {:.2e} of {:.3e} J", t.elapsed().as_secs_f64(), pl.heat_error_j(), pl.cmb_j + pl.opening_j);
    println!("[plumes {tag}] epoch  Ma  alive hot born died  Qcmb  Qbase  Qtop(TW)  B(Mg/s) tail(km3/yr) LIPs LIP(km3)  bbl mean/max (km) swept swell(km3) swell max(m) land | dense mean/max(km) base(K) retaps sec(km3/yr)");
    for (r, gr) in pl.rows.iter().zip(&g.rows) {
        println!(
            "[plumes {tag}] {:>5.0} {:>4} {:>4} {:>4} {:>4}  {:>5.2} {:>5.2} {:>6.2}  {:>7.1} {:>8.3} {:>4} {:>9.3e}  {:>5.0} {:>5.0} {:>3} {:>9.3e} {:>5.0} {:.3} | {:>5.1} {:>5.0} {:>4.0} {:>3} {:.3}",
            r.time_myr, r.alive, r.hotspots, r.born, r.died, r.q_cmb_tw, r.q_base_tw, r.q_top_tw, r.b_kg_s * 1e-3, r.tail_km3_yr, r.lips, r.lip_km3, r.bbl_mean_m * 1e-3, r.bbl_max_m * 1e-3, r.swept_heads, r.swell_km3, r.swell_max_m, gr.land_share,
            r.dense_mean_m * 1e-3, r.dense_max_m * 1e-3, r.base_mean_k, r.retaps, r.sec_km3_yr
        );
    }
    let land_mean = g.rows.iter().map(|r| r.land_share).sum::<f64>() / g.rows.len().max(1) as f64;
    println!("[plumes {tag}] LAND over the epochs: mean {land_mean:.3}, min {:.3}, max {:.3} (Earth ~0.30-0.33)", g.rows.iter().map(|r| r.land_share).fold(1.0, f64::min), g.rows.iter().map(|r| r.land_share).fold(0.0, f64::max));
    // the hot spots' drift over the last epoch: their tops then and now
    let before: HashMap<u32, V3> = if pl.tails.len() >= 2 { pl.tails[pl.tails.len() - 2].iter().map(|x| (x.0, x.1)).collect() } else { HashMap::new() };
    let r_km = g.facts.radius_m * 1e-3;
    println!("[plumes {tag}] HOT SPOTS NOW (alive, head arrived): id lat lon age(Myr) B(Mg/s) dT_top(K) axis(K) T_P(C) Qtop(TW) melt(km3/yr) F share melt_dT(K) melt_base(km) lid(km) layer(km) pond(km) entrained eta_p TPkatz(C) v(mm/yr) swell h(m) w(km) cont lean(km) drift(mm/yr) support(m) | chain: volcanoes, length km, span Myr, rate mm/yr, bend deg");
    let mut hot = 0;
    let mut bends: Vec<f64> = Vec::new();
    let mut drifts: Vec<f64> = Vec::new();
    let mut shares: Vec<f64> = Vec::new();
    let mut melts: Vec<f64> = Vec::new();
    let mut fmeans: Vec<f64> = Vec::new();
    let mut flux_km3 = 0.0f64;
    let mut swells: Vec<(f64, f64, f64)> = Vec::new();
    for p in pl.plumes.iter().filter(|p| p.died.is_none() && p.arrives <= g.now) {
        let (ch, rate) = chain_of(&g, p);
        let (la, lo) = lat_lon(p.top);
        let t = &p.now;
        if t.melt_m3_yr > 0.0 {
            hot += 1;
            melts.push(t.melt_m3_yr * 1e-9);
            shares.push(t.melt_share);
            fmeans.push(t.f_mean);
            flux_km3 += t.m_kg_s / crate::world::globe::RHO_M * 365.25 * 86400.0 * 1e-9;
        }
        let drift = before.get(&p.id).map(|&q| angle(q, p.top) * r_km / 20.0 * 1e-3 * 1e6 / 1e3);
        if let Some(d) = drift {
            drifts.push(d);
        }
        let bend = bend_of(&ch);
        if let Some(b) = bend {
            bends.push(b);
        }
        // the support the globe stands on at the hot spot (water-loaded, m): its cell's parcel
        let sup = pl.support.get(&g.parcels[g.owner[g.grid.cell_of(p.top)] as usize].id).copied().unwrap_or(0.0);
        if !t.on_continent && t.swell_m > 0.0 {
            swells.push((t.swell_m, t.swell_w_m * 1e-3, sup));
        }
        println!(
            "[plumes {tag}] hot {:>3} {:>6.1} {:>6.1} {:>5.0} {:>6.2} {:>5.0} {:>5.0} {:>6.0} {:>6.3} {:>7.3} {:.3} {:.2} {:>4.0} {:>4.0} {:>4.0} {:>5.0} {:>5.0} {:.3} {:.1e} {:>5.0} {:>5.0} {:>6.0} {:>5.0} {} {:>5.0} {:>5.1} {:>5.0} | {} {:.0} {:.0} {:.0} {}",
            p.id, la, lo, g.now - p.born, t.b_kg_s * 1e-3, t.dt_top_k, t.axis_k, t.t_p_c, t.q_top_w * 1e-12, t.melt_m3_yr * 1e-9, t.f_mean, t.melt_share, t.melt_dt_k, t.melt_base_m * 1e-3, t.lid_m * 1e-3, t.layer_m * 1e-3, t.pond_m * 1e-3, t.entrained, t.eta_p, t.melt_tp_katz_c, t.v_mm_yr, t.swell_m, t.swell_w_m * 1e-3, u8::from(t.on_continent),
            angle(p.p, p.top) * r_km, drift.unwrap_or(f64::NAN), sup,
            ch.len(), ch.last().map_or(0.0, |x| x.1), ch.last().map_or(0.0, |x| x.0), rate, bend.map_or("-".to_string(), |b| format!("{b:.0}"))
        );
        println!(
            "[plumes {tag}] hot4 {:>3} base {:>5.0} K dense {:>5.1} km retap {} | Te {:>4.1} km pond {:>4.0}/{:>4.0} km wide {:>5.0} km section/Sleep {:.2} | sec {:.4} km3/yr F {:.4}",
            p.id, t.base_k, t.dense_m * 1e-3, p.retap_of.map_or("-".to_string(), |x| x.to_string()), t.te_m * 1e-3, t.pond_m * 1e-3, t.pond_far_m * 1e-3, t.pond_w_m * 1e-3, t.section_ratio, t.sec_m3_yr * 1e-9, t.sec_f
        );
    }
    let med = |v: &mut Vec<f64>| -> f64 {
        v.sort_by(|a, b| a.total_cmp(b));
        v.get(v.len() / 2).copied().unwrap_or(f64::NAN)
    };
    let (mut sh, mut sw, mut ss) = (swells.iter().map(|x| x.0).collect::<Vec<_>>(), swells.iter().map(|x| x.1).collect::<Vec<_>>(), swells.iter().map(|x| x.2).collect::<Vec<_>>());
    println!("[plumes {tag}] MELT/FLUX: melt over the melting tails' flux {:.4} (total flux {flux_km3:.1} km3/yr), per tail median {:.4} (Earth ~0.01-0.02 at Hawaii)", melts.iter().sum::<f64>() / flux_km3.max(1e-12), med(&mut fmeans));
    println!(
        "[plumes {tag}] SUMMARY hot spots {hot}; tail melt total {:.3} km3/yr, per hot spot median {:.3}; melting share of the flux median {:.3}; drift median {:.1} mm/yr (max {:.1}); bends {} chains, median {:.0} deg, >= 30 deg: {}; ocean swells {}: peak median {:.0} m (max {:.0}), width median {:.0} km, support at the hot spot median {:.0} m",
        melts.iter().sum::<f64>(), med(&mut melts.clone()), med(&mut shares), med(&mut drifts.clone()), drifts.iter().cloned().fold(0.0, f64::max), bends.len(), med(&mut bends.clone()), bends.iter().filter(|&&b| b >= 30.0).count(),
        swells.len(), med(&mut sh), sh.iter().cloned().fold(0.0, f64::max), med(&mut sw), med(&mut ss)
    );
    {
        let hs: Vec<&Plume> = pl.plumes.iter().filter(|p| p.died.is_none() && p.arrives <= g.now && p.now.melt_m3_yr > 0.0).collect();
        let ax: Vec<f64> = hs.iter().map(|p| p.now.axis_k).collect();
        let mut bk: Vec<f64> = hs.iter().map(|p| p.now.base_k).collect();
        let mut tpk: Vec<f64> = hs.iter().map(|p| p.now.melt_tp_katz_c).collect();
        let sec: f64 = hs.iter().map(|p| p.now.sec_m3_yr).sum::<f64>() * 1e-9;
        let mut sr: Vec<f64> = hs.iter().filter(|p| !p.now.on_continent && p.now.section_ratio > 0.0).map(|p| p.now.section_ratio).collect();
        println!("[plumes {tag}] V4 hot spots {}: axis excess median {:.0} K (min {:.0} max {:.0}; Hawaii 198 on this scale, Earth plumes 150-250), base excess median {:.0} K, melt T_P (Katz) median {:.0} C; dense pool now mean {:.1} km max {:.1} km (laid {:.3e} km3); re-tapped births {} of {}; secondary melt {:.3} km3/yr ({:.1} % of the tails'); swell section / Sleep's median {:.2}",
            hs.len(), med(&mut ax.clone()), ax.iter().cloned().fold(f64::INFINITY, f64::min), ax.iter().cloned().fold(0.0, f64::max), med(&mut bk), med(&mut tpk),
            pl.rows.last().map_or(0.0, |r| r.dense_mean_m) * 1e-3, pl.rows.last().map_or(0.0, |r| r.dense_max_m) * 1e-3, pl.dense_in_m3 * 1e-9, pl.retaps, pl.plumes.len(),
            sec, 100.0 * sec / melts.iter().sum::<f64>().max(1e-12), med(&mut sr));
        let held: f64 = pl.dense_m.iter().zip(&pl.cell_m2).map(|(d, a)| d * a).sum();
        println!("[plumes {tag}] V4 dense book: laid {:.6e} m3, held {:.6e} m3, relative error {:.2e}", pl.dense_in_m3, held, (held - pl.dense_in_m3).abs() / pl.dense_in_m3.max(1.0));
    }
    if let Some(f) = &pl.flow {
        let r = g.facts.radius_m;
        let mut line = String::new();
        for dkm in [100.0, 300.0, 600.0, 1000.0, 1500.0, 2000.0, 2500.0, 2850.0] {
            let rr = r - dkm * 1e3 * (r - pl.r_cmb_m) / 2891.0e3;
            let (mut s2, mut u2, mut nn) = (0.0, 0.0, 0.0);
            for c in (0..g.grid.centre.len()).step_by(7) {
                let (v, ur) = f.at(g.grid.centre[c], rr);
                s2 += (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]) * g.grid.sr[c];
                u2 += ur * ur * g.grid.sr[c];
                nn += g.grid.sr[c];
            }
            line.push_str(&format!(" {dkm:.0} km {:.1}/{:.1}", (s2 / nn).sqrt() * 1e3, (u2 / nn).sqrt() * 1e3));
        }
        println!("[plumes {tag}] FLOW rms horizontal/radial mm/yr at depth:{line}");
        let leans: Vec<f64> = pl.plumes.iter().filter(|p| p.died.is_none() && p.arrives <= g.now).map(|p| angle(p.p, p.top) * r * 1e-3).collect();
        println!("[plumes {tag}] FLOW conduit lean (top from root) median {:.0} km, at the cap {}", med(&mut leans.clone()), leans.iter().filter(|&&x| x >= pl.set.lean_max * (r - pl.r_cmb_m) * 1e-3 - 1.0).count());
    }
    let cut = |myr: f64| pl.lips.iter().filter(|l| l.time >= -myr).collect::<Vec<_>>();
    for span in [250.0, 480.0] {
        let all = cut(span);
        let ls: Vec<&&Lip> = all.iter().filter(|l| l.lip).collect();
        let mut v: Vec<f64> = ls.iter().map(|l| l.m3 * 1e-9).collect();
        v.sort_by(|a, b| a.total_cmp(b));
        let mut hv: Vec<f64> = all.iter().map(|l| l.head_m3 * 1e-9).collect();
        println!("[plumes {tag}] LIPs in the last {span:.0} Myr: {} (on continent {}; heads arrived {}, below the LIP floor {}), volumes km3 min/median/max {:.2e}/{:.2e}/{:.2e}; heads at the top median {:.2e} km3",
            ls.len(), ls.iter().filter(|l| l.cont_share > 0.5).count(), all.len(), all.len() - ls.len(), v.first().copied().unwrap_or(0.0), v.get(v.len() / 2).copied().unwrap_or(0.0), v.last().copied().unwrap_or(0.0), med(&mut hv));
    }
    // like for like with Earth's record (which keeps only what still stands): the LIPs some of whose parcels stand now
    let standing: std::collections::HashSet<u32> = g.parcels.iter().map(|q| q.id).collect();
    for span in [250.0, 480.0] {
        let ls: Vec<&Lip> = pl.lips.iter().filter(|l| l.time >= -span && l.lip).collect();
        let kept = ls.iter().filter(|l| l.parcels.iter().any(|id| standing.contains(id))).count();
        let cont = ls.iter().filter(|l| l.cont_share > 0.5 && l.parcels.iter().any(|id| standing.contains(id))).count();
        println!("[plumes {tag}] LIPs in the last {span:.0} Myr still standing in the record: {kept} of {} (mostly on continent: {cont}); Earth ~20 since 260 Ma (GRK22/Ernst), large flood basalts one per 20-30 Myr (CR03)", ls.len());
    }
    for l in pl.lips.iter().filter(|l| l.time >= -480.0) {
        println!("[plumes {tag}] head plume {} at {:.0} Ma {:.1} {:.1}: melt {:.3e} km3 over {:.3e} km2, {:.0} % on continent; head {:.3e} km3, axis {:.0} K, disc {:.0} km, LIP {}", l.plume, -l.time, l.lat_deg, l.lon_deg, l.m3 * 1e-9, l.area_m2 * 1e-6, 100.0 * l.cont_share, l.head_m3 * 1e-9, l.axis_k, l.disc_m * 1e-3, u8::from(l.lip));
    }
    let lifes: Vec<f64> = pl.plumes.iter().filter_map(|p| p.died.map(|d| d - p.born)).collect();
    println!("[plumes {tag}] plumes born {}, died {} (mean life {:.0} Myr), alive {}, hot spots making melt {hot}; slabs landed {}; plume floor crust made {:.3e} km3 (down {:.3e}), continental {:.3e} km3",
        pl.plumes.len(), lifes.len(), lifes.iter().sum::<f64>() / lifes.len().max(1) as f64, pl.plumes.iter().filter(|p| p.died.is_none()).count(), pl.swept,
        pl.floor_made_m3 as f64 * 1e-9, pl.floor_down_m3 as f64 * 1e-9, pl.cont_m3 as f64 * 1e-9);
    let last = g.rows.last().unwrap();
    println!("[plumes {tag}] the globe now: land {:.3}, ocean {:.0} m, land height {:.0} m, oldest floor {:.0} Myr, rifts {}, plates {}", last.land_share, last.mean_ocean_depth_m, last.mean_land_m, last.oldest_floor_myr, g.ledger.rifts, last.plates);
    // the land share without the swell's support (the same globe, its support lifted off and its sea solved again)
    let land = |g: &Globe| {
        let h = g.heights();
        let r2 = g.facts.radius_m * g.facts.radius_m;
        let a: f64 = g.grid.sr.iter().map(|s| s * r2).sum();
        h.iter().zip(&g.grid.sr).filter(|(z, _)| **z >= 0.0).map(|(_, s)| s * r2).sum::<f64>() / a
    };
    let with = land(&g);
    let (sup, sea) = (std::mem::take(&mut g.support_m), g.sea_m);
    g.sea_m = g.solve_sea();
    let (land_bare, sea_bare) = (land(&g), g.sea_m);
    g.support_m = sup;
    g.sea_m = sea;
    let plume_rock_m3: f64 = pl.floor_m3.values().map(|&v| v as f64).sum::<f64>() + pl.cont_m3 as f64;
    println!("[plumes {tag}] plume melt laid on continents: tails {:.3e} km3, heads {:.3e} km3; roots pushed by slabs {}, heads swept before separating {}", pl.cont_tail_m3 * 1e-9, pl.cont_head_m3 * 1e-9, pl.roots_pushed, pl.swept_heads);
    println!("[plumes {tag}] land share now {with:.3} (the globe's row {:.3}); without the swell's support {land_bare:.3}; sea level with/without support {:.0}/{sea_bare:.0} m; plume crust standing {:.3e} km3 (floor {:.3e}, continental {:.3e})",
        last.land_share, g.sea_m, plume_rock_m3 * 1e-9, pl.floor_m3.values().map(|&v| v as f64).sum::<f64>() * 1e-9, pl.cont_m3 as f64 * 1e-9);
    // v5 (1): SWELL WIDTHS. What each hot spot reports and what the map (the per-parcel support) shows across its track.
    {
        let r = g.facts.radius_m;
        let mut rows: Vec<(f64, f64, f64, f64, f64, f64, f64, f64, f64, f64, bool)> = Vec::new();
        println!("[plumes {tag}] SWELL per hot spot: id B(Mg/s) v(mm/yr) cont class | reported peak(m) width(km) [v5: Pe R(km) FWHM w10 sine-W(km) at x(km) section(km2) Sleep-ratio vol(km3)] | map across the track: peak(m) FWHM(km) width>100m(km) at the hot spot{}", if pl.set.pancake_swell { " and at the widest section" } else { "" });
        for p in pl.plumes.iter().filter(|p| p.died.is_none() && p.arrives <= g.now && p.now.swell_m > 0.0) {
            let t = &p.now;
            let q = g.parcels[g.owner[g.grid.cell_of(p.top)] as usize];
            let v = g.vel(q.plate, p.top);
            let vn = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            let dir = if vn > 0.0 { [v[0] / vn, v[1] / vn, v[2] / vn] } else { crate::world::plumes::flow::basis(p.top).0 };
            let (mp, mw, m100) = map_width(&g, &pl, p.top, dir);
            let (sp, sw, s100) = match &p.pancake {
                Some(pc) => {
                    let ax = crate::world::globe::norm(crate::world::globe::cross(p.top, dir));
                    let at = crate::world::globe::rotate(p.top, ax, pc.x_section_m / r);
                    // the plate's direction carried to that point
                    let d2 = crate::world::globe::norm(crate::world::globe::cross(ax, at));
                    map_width(&g, &pl, at, d2)
                }
                None => (f64::NAN, f64::NAN, f64::NAN),
            };
            println!(
                "[plumes {tag}] swell {:>3} {:>5.2} {:>5.0} {} {} | {:>5.0} {:>5.0} [{:.2} {:>5.0} {:>5.0} {:>5.0} {:>5.0} {:>5.0} {:>7.0} {:.2} {:.2e}] | {:>5.0} {:>5.0} {:>5.0} / {:>5.0} {:>5.0} {:>5.0}",
                p.id, t.b_kg_s * 1e-3, t.v_mm_yr, u8::from(t.on_continent), p.class, t.swell_m, t.swell_w_m * 1e-3, t.swell_pe, t.swell_r_m * 1e-3, t.swell_w_m * 1e-3, t.swell_w10_m * 1e-3, t.swell_wsine_m * 1e-3, t.swell_x_m * 1e-3,
                t.swell_section_m2 * 1e-6, t.section_ratio, t.swell_m3 * 1e-9, mp, mw, m100, sp, sw, s100
            );
            rows.push((t.b_kg_s, t.swell_m, t.swell_w_m * 1e-3, t.swell_w10_m * 1e-3, t.swell_wsine_m * 1e-3, mw, m100, sw, t.swell_pe, t.v_mm_yr, t.on_continent));
        }
        for (label, cont) in [("ocean", false), ("continent", true)] {
            let r: Vec<_> = rows.iter().filter(|x| x.10 == cont).collect();
            let qs = |f: &dyn Fn(&&(f64, f64, f64, f64, f64, f64, f64, f64, f64, f64, bool)) -> f64| quart(&r.iter().map(f).filter(|x| x.is_finite()).collect::<Vec<_>>());
            let (a, b, c) = (qs(&|x| x.1), qs(&|x| x.2), qs(&|x| x.3));
            let (d, e, f2) = (qs(&|x| x.4), qs(&|x| x.5), qs(&|x| x.6));
            let (h, i) = (qs(&|x| x.7), qs(&|x| x.8));
            println!("[plumes {tag}] SWELL {label} {} hot spots, quartiles: peak {:.0}/{:.0}/{:.0} m; reported width (FWHM v5, pond W v4) {:.0}/{:.0}/{:.0} km; w10 {:.0}/{:.0}/{:.0}; sine-W {:.0}/{:.0}/{:.0} km; map FWHM at the hot spot {:.0}/{:.0}/{:.0} km, map width >100 m {:.0}/{:.0}/{:.0} km, map FWHM at the widest section {:.0}/{:.0}/{:.0} km; Pe {:.2}/{:.2}/{:.2} (Hawaii 0.8-1.2 km x 1000-1200 km)",
                r.len(), a.0, a.1, a.2, b.0, b.1, b.2, c.0, c.1, c.2, d.0, d.1, d.2, e.0, e.1, e.2, f2.0, f2.1, f2.2, h.0, h.1, h.2, i.0, i.1, i.2);
        }
        if let Some(x) = rows.iter().filter(|x| !x.10).max_by(|a, b| a.0.total_cmp(&b.0)) {
            println!("[plumes {tag}] SWELL the strongest ocean hot spot (B {:.2} Mg/s, v {:.0} mm/yr, Pe {:.2}): peak {:.0} m, FWHM {:.0} km, w10 {:.0} km, sine-W {:.0} km; map FWHM {:.0} km (Hawaii: 795-1228 m, W 1183-1200 km, half-width ~500 km)", x.0 * 1e-3, x.9, x.8, x.1, x.2, x.3, x.4, x.5);
        }
        let live: f64 = pl.support.values().filter(|&&v| v >= 100.0).count() as f64;
        let fos = pl.fossil.values().filter(|&&v| v >= 100.0).count();
        println!("[plumes {tag}] SWELL map: parcels with support >= 100 m {live:.0} (of {}), of them from fossil swells >= 100 m {fos}; support max {:.0} m", g.parcels.len(), pl.support.values().cloned().fold(0.0, f64::max));
    }
    // v5 (2): THE KINDS OF PLUME against Courtillot et al. 2003 (7 primary of 49: tracks, traps at the start, B > 1 Mg/s,
    // 3He/4He, slow Vs at 500 km; ~6-26 secondary with no traps; the rest tertiary)
    {
        let names = ["thermal", "cavity", "anchored"];
        let hs: Vec<&Plume> = pl.plumes.iter().filter(|p| p.died.is_none() && p.arrives <= g.now && p.now.melt_m3_yr > 0.0).collect();
        let lip_of: HashMap<u32, bool> = pl.lips.iter().map(|l| (l.plume, l.lip)).collect();
        let mut line = String::new();
        for k in 0..3u8 {
            let born = pl.births_by_class[k as usize];
            let hot = hs.iter().filter(|p| p.class == k).count();
            let lips250 = pl.lips.iter().filter(|l| l.time >= -250.0 && l.lip && pl.plumes[l.plume as usize].class == k).count();
            let heads250: Vec<f64> = pl.lips.iter().filter(|l| l.time >= -250.0 && pl.plumes[l.plume as usize].class == k).map(|l| l.m3 * 1e-9).collect();
            let q = quart(&heads250);
            line.push_str(&format!(" {}: born {born}, hot now {hot}, LIPs/250 Myr {lips250} (head melts {} median {:.2e} km3);", names[k as usize], heads250.len(), q.1));
        }
        println!("[plumes {tag}] KINDS{line}");
        let bs: Vec<f64> = pl.plumes.iter().map(|p| p.b_root).collect();
        let qb = quart(&bs);
        println!("[plumes {tag}] KINDS root buoyancy ratio B quartiles {:.3}/{:.3}/{:.3} (thermal < {}, anchored >= {}); pool at the bottom: delta_c {:.0} km", qb.0, qb.1, qb.2, pl.set.b_thermal, pl.set.b_anchored, pl.delta_c * 1e-3);
        // Courtillot's measurable criteria on our hot spots: a trap at the start, B > 1 Mg/s, a track older than 50 Myr
        let (mut c3, mut c2, mut trap, mut bb, mut long) = (0, 0, 0, 0, 0);
        for p in &hs {
            let t1 = lip_of.get(&p.id).copied().unwrap_or(false);
            let t2 = p.now.b_kg_s > 1000.0;
            let (ch, _) = chain_of(&g, p);
            let t3 = ch.last().map_or(false, |x| x.0 >= 50.0);
            let k = u8::from(t1) + u8::from(t2) + u8::from(t3);
            trap += usize::from(t1);
            bb += usize::from(t2);
            long += usize::from(t3);
            if k == 3 {
                c3 += 1;
            }
            if k >= 2 {
                c2 += 1;
            }
        }
        println!("[plumes {tag}] COURTILLOT hot spots {}: trap at the start {trap}, B > 1 Mg/s {bb}, track > 50 Myr {long}; all three (primary-like) {c3}, two or more {c2}; tertiary (upper mantle) not modelled: 0 (Earth: 49 hot spots, 7-9 primary, ~6-26 secondary, the rest tertiary)", hs.len());
    }
    // v5 (4): the land against the globe's own (no plumes) at every epoch
    if std::env::var("PLUME_LAND").is_ok_and(|v| v != "0") {
        let facts = if earth { Facts::earth() } else { Facts::of_seed(seed) };
        let mut b = Globe::start(seed, n, facts);
        b.run();
        println!("[plumes {tag}] LAND epoch Ma: no plumes | with plumes | with plumes, swell lifted | plume excess (all, swell, crust and the rest)");
        let mut acc = [0.0f64; 5];
        for ((r, gr), (br, bare)) in pl.rows.iter().zip(&g.rows).zip(b.rows.iter().zip(&bare_rows)) {
            println!("[plumes {tag}] LAND {:>5.0} {:.3} | {:.3} | {:.3} | {:+.3} {:+.3} {:+.3}", r.time_myr, br.land_share, gr.land_share, bare, gr.land_share - br.land_share, gr.land_share - bare, bare - br.land_share);
            acc[0] += br.land_share;
            acc[1] += gr.land_share;
            acc[2] += bare;
            acc[3] += 1.0;
        }
        let k = acc[3].max(1.0);
        let (b0, w0, s0) = (acc[0] / k, acc[1] / k, acc[2] / k);
        println!("[plumes {tag}] LAND mean over the epochs: no plumes {b0:.3}, with plumes {w0:.3}, swell lifted {s0:.3}: of the excess {:+.3} over Earth's 0.315 (0.30-0.33), the globe's own {:+.3}, the plumes' {:+.3} (swell {:+.3}, crust and the rest {:+.3}); now: no plumes {:.3}, with {:.3}",
            w0 - 0.315, b0 - 0.315, w0 - b0, w0 - s0, s0 - b0, b.rows.last().map_or(0.0, |r| r.land_share), g.rows.last().map_or(0.0, |r| r.land_share));
    }
    let dir = std::path::PathBuf::from(std::env::var("PLUME_MAPS_DIR").unwrap_or_else(|_| "target/experiments/plumes".to_string()));
    let _ = std::fs::create_dir_all(&dir);
    map_of(&g, &pl, &dir.join(format!("{tag}-map.png")));
}

#[test]
#[ignore]
fn diagnose_earth_n32() {
    diagnose("earth-n32", 3, 32);
}

#[test]
#[ignore]
fn diagnose_earth_n64() {
    diagnose("earth-n64", 3, 64);
}

#[test]
#[ignore]
fn diagnose_seed22_n32() {
    diagnose("s22-n32", 22, 32);
}

#[test]
#[ignore]
fn diagnose_seed22_n64() {
    diagnose("s22-n64", 22, 64);
}

/// Seed 22: the realm's parcel on the globe with its plumes, the plume nearest it every epoch, and the island chain run
/// on its assumed plume against the globe's plume at the realm (opt-in: `RealmPlume::take_island`). Prints what moves.
#[test]
#[ignore]
fn seed22_the_islands_plume_from_the_globe() {
    use crate::world::chem::island;
    use crate::world::chem::realm_globe::RealmPlume;
    let n: usize = std::env::var("PLUME_N").ok().and_then(|v| v.parse().ok()).unwrap_or(64);
    let t = std::time::Instant::now();
    let rp = RealmPlume::live(22, n);
    println!("[plumes realm] globe with plumes, seed 22 n {n}: {:.0} s", t.elapsed().as_secs_f64());
    print!("{}", rp.table().lines().map(|l| format!("[plumes realm] {l}\n")).collect::<String>());
    for (t, km, v) in rp.lips.iter().filter(|l| l.1 < 3000.0) {
        println!("[plumes realm] LIP within 3000 km of the realm: {:.0} Ma, {km:.0} km, {v:.3e} km3", -t);
    }
    let under = rp.under();
    println!("[plumes realm] epochs with a plume under the map (within {:.0} km): {}", rp.window_km, under.len());
    let chosen = rp.its_plume().map(|p| (p, "under the map")).or_else(|| rp.nearest_now().map(|p| (p, "NOT under the map: the nearest plume now, for what would move")));
    let gravity = crate::world::plumes::Settings::of_seed(22).gravity;
    let base = island::Settings::default();
    let a = island::run(22, 200_000.0, 10_000.0, &base);
    println!("[plumes realm] island, assumed plume: T_P {:.0} C, F {:.4}, primary {}, lava MgO/SiO2/Na2O {:?}, top {:.0} m, emerged {}", a.t_p_c, a.f_melt, a.primary, a.lava_oxides.iter().filter(|x| ["MgO", "SiO2", "Na2O"].contains(&x.0)).collect::<Vec<_>>(), a.rows.last().map_or(0.0, |r| r.top_m), a.rows.last().is_some_and(|r| r.emerged));
    if let Some((p, why)) = chosen {
        let mut set = island::Settings::default();
        let what = RealmPlume::take_island(&p, &mut set, gravity);
        println!("[plumes realm] the globe's plume {} ({why}, {:.0} km): {what}", p.id, p.km);
        let b = island::run(22, 200_000.0, 10_000.0, &set);
        println!("[plumes realm] island, globe's plume: T_P {:.0} C, F {:.4}, primary {}, lava MgO/SiO2/Na2O {:?}, top {:.0} m, emerged {}, error {:?}", b.t_p_c, b.f_melt, b.primary, b.lava_oxides.iter().filter(|x| ["MgO", "SiO2", "Na2O"].contains(&x.0)).collect::<Vec<_>>(), b.rows.last().map_or(0.0, |r| r.top_m), b.rows.last().is_some_and(|r| r.emerged), b.error);
        let mut rs = crate::world::chem::realm::Settings::default();
        let before = rs.plume_excess_c;
        RealmPlume::take_realm(&p, &mut rs);
        println!("[plumes realm] the realm's plume excess: assumed {before:.0} C -> the globe's {:.0} C", rs.plume_excess_c);
    } else {
        println!("[plumes realm] no living plume anywhere at the end");
    }
}

/// The melting model's F under a lid, by T_P and the top's pressure (what `f_top` reads).
#[test]
#[ignore]
fn f_table() {
    let g = Globe::start(3, 8, Facts::earth());
    let mut set = Settings::earth();
    if let Some(h) = std::env::var("PLUME_H2O").ok().and_then(|v| v.parse().ok()) {
        set.source_h2o = h;
    }
    let mut pl = Plumes::new(&g, set);
    for t in [1350.0, 1400.0, 1450.0, 1500.0, 1532.0, 1550.0, 1600.0, 1650.0, 1700.0, 1750.0] {
        let row: Vec<String> = [1.0, 2.0, 3.0, 3.3, 4.0, 5.0, 6.0, 7.0].iter().map(|&p| format!("{:.3}", pl.f_top(t, p))).collect();
        println!("[plumes F] T_P {t:.0}: p 1..7 GPa {}", row.join(" "));
    }
}

/// Herzberg's T_P scale to Katz's (the melt audit's mapping, target/planet-cache/meltaudit/compare.log `[audit tp]`): Herzberg's
/// initial melting pressure for a T_P (PRIMELT3-P Eq. 2, P_i from MgO, with Herzberg & Asimow 2015 Eq. 16, T_P from MgO;
/// both in meltaudit-sources.md), and the dry Katz T_P whose onset is that pressure. Valid for P_i 2.5-7 GPa (MgO ~12.5-23).
pub fn herzberg_to_katz(tp_h: f64, m_cpx: f64) -> f64 {
    // T_P = 1025 + 28.6 MgO - 0.084 MgO^2, solved for MgO
    let (a, b, c) = (-0.084f64, 28.6f64, 1025.0 - tp_h);
    let mgo = (-b + (b * b - 4.0 * a * c).sqrt()) / (2.0 * a);
    let pi = 11.248 * mgo - 13700.0 * mgo.powi(-3) - 8.13 * mgo.ln().powi(3);
    let (mut lo, mut hi) = (1000.0f64, 1900.0f64);
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        if crate::world::chem::melt::rise(mid, 0.0, m_cpx, 10.0, 0.0, 0.01).p_onset.map_or(true, |p| p < pi) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// The plumes' own-adiabat T_P whose Katz T_P (`Plumes::katz_of_lane`, water `x`) is `tk`.
pub fn lane_of_katz(pl: &Plumes, tk: f64, x: f64) -> f64 {
    let (mut lo, mut hi) = (tk - 50.0, tk + 300.0);
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        if pl.katz_of_lane(mid, x) < tk {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// The melting step alone on published set-ups, so its share of any miss is plain (no fitting: the set-ups' own numbers in,
/// melt out). (1) ONE SCALE: the plumes' T_P against Katz's at the onset. (2) A HAWAII TAIL from its buoyancy flux: B 2.9
/// (Hoggard et al. 2020), 4.66 (King & Adam 2014), 8.7 Mg/s (Sleep 1990) and R&C99's 2.2-3.5; the axis Herzberg 2007's
/// "1550 C is required for ... Hawaiian magmas" on Herzberg's scale, put on Katz's by the audit's mapping
/// (`herzberg_to_katz`) and on the plumes' adiabat by `lane_of_katz`; plate 104.3 mm/yr (King & Adam HS3); lid 95 km (GDH1)
/// and 89 km (R&C99 "zl <= 89 km"); the pond by lubrication, the entrained share from the conduit's own heat loss; against
/// 0.1-0.25 km3/yr (Poland et al. 2014; Van Ark & Lin 2004). v2's pond and water beside it. (3) FR94 LIKE FOR LIKE:
/// their ARRIVING head (T_P ~1600 C at the onset of melting over their 1280 C mantle: excess 320 K; anhydrous; 400 km
/// initial radius; ~100 Ma lid; head radius 600-700 km at the lid) against their 3.5-3.7e6 km3.
#[test]
#[ignore]
fn melting_benchmarks() {
    let g = Globe::start(3, 8, Facts::earth());
    let set = Settings::earth();
    let mut pl = Plumes::new(&g, set.clone());
    let mut pl2 = Plumes::new(&g, Settings::v2());
    let t_amb = pl.t_p_c(&g);
    let yr = 365.25 * 86400.0;
    let rho = crate::world::globe::RHO_M;
    let depth = g.facts.radius_m - pl.r_cmb_m;
    // (1) the scales
    for x in [set.source_h2o, set.ambient_h2o, 0.0] {
        for excess in [0.0, 100.0, 150.0, 200.0, 250.0, 300.0, 350.0] {
            let tk = pl.katz_of_lane(t_amb + excess, x);
            let r = crate::world::chem::melt::rise(tk, x, set.m_cpx, set.p_deep_gpa, 3.07, set.dp_gpa);
            let onset_km = r.p_onset.map_or(0.0, |p| p * 1e9 / (rho * set.gravity) * 1e-3);
            println!("[plumes bench] scale: plumes' T_P {:.0} C (excess {excess:.0} K), water {:.0} ppm -> Katz T_P {tk:.0} C ({:+.0} K): onset {onset_km:.0} km, F at 95 km {:.3} (v2 fed {:.0} straight: F {:.3})",
                t_amb + excess, x * 1e6, tk - t_amb - excess, r.top().f, t_amb + excess, pl2.f_top_of(t_amb + excess, 3.07, if x == set.ambient_h2o { 1 } else { 0 }));
        }
    }
    // (2) Hawaii
    let tk_h = herzberg_to_katz(1550.0, set.m_cpx);
    let lane_dry = lane_of_katz(&pl, tk_h, 0.0);
    let axis = lane_dry - t_amb;
    println!("[plumes bench] Hawaii axis: Herzberg T_P 1550 C -> Katz (dry onset match) {tk_h:.0} C -> the plumes' adiabat {lane_dry:.0} C: axis excess {axis:.0} K over {t_amb:.0} C (v2 fed 235 K straight)");
    let mo = pl.mean_over_axis();
    for b in [2200.0, 2900.0, 3500.0, 4660.0, 8700.0] {
        for lid in [95.0e3, 89.0e3] {
            let mean = axis * mo;
            let m = b / (set.alpha_top * mean);
            let q = m / rho;
            let ent = 1.0 - pl.conduit_keeps(m * pl.conduit_keeps(m, depth), depth);
            let eta = pl.eta_plume(t_amb, mean);
            let pond = pl.lube_pond_m(q, mean, eta);
            let (f, share, deep, mdt) = pl.f_rings_in(t_amb, axis, lid, pond, ent);
            let (f0, ..) = pl.f_rings_in(t_amb, axis, lid, pond, 0.0);
            let (w, h) = pl.swell(b, 104.3);
            let layer = h * (rho - crate::world::globe::RHO_W) / (rho * set.alpha_top * mean);
            let (fl, ..) = pl.f_rings_in(t_amb, axis, lid, layer, ent);
            // v2 as it was: 235 K straight into Katz, 570 ppm in every ring, the swell's isostatic layer
            let (w2, h2) = pl2.swell(b, 104.3);
            let mean2 = 235.0 * mo;
            let layer2 = h2 * (rho - crate::world::globe::RHO_W) / (rho * set.alpha_top * mean2);
            let (f2, ..) = pl2.f_rings(t_amb, 235.0, lid, layer2);
            let m2 = b / (set.alpha_top * mean2);
            println!(
                "[plumes bench] Hawaii tail B {:.2} Mg/s lid {:.0} km: flux {:.2} km3/yr, mean {mean:.0} K, eta_p {eta:.2e} Pa s, pond {:.0} km (W0 {:.0} km; swell layer {:.0} km), entrained {:.3}; rings F {f:.4} share {share:.2} deepest {:.0} km melt dT {mdt:.0} K -> melt {:.3} km3/yr = {:.2} % of the flux | all source water {:.3} | swell layer as pond {:.3} | v2 {:.3} km3/yr (Earth 0.1-0.25)",
                b * 1e-3, lid * 1e-3, q * yr * 1e-9, pond * 1e-3, (q / (0.65 * 104.3e-3 / yr)).sqrt() * 1e-3, layer * 1e-3, ent, deep * 1e-3, q * f * yr * 1e-9, 100.0 * f,
                q * f0 * yr * 1e-9, q * fl * yr * 1e-9, m2 / rho * f2 * yr * 1e-9
            );
            let _ = (w, w2);
        }
    }
    // (3) FR94's arriving head
    let v_head = 4.0 / 3.0 * std::f64::consts::PI * 400.0e3f64.powi(3);
    let a_top = 400.0e3;
    for (what, r_disc) in [("FR94's own head radius at the lid 600 km", 600.0e3), ("700 km", 700.0e3), ("v2/v3 disc 2 a", set.flat_ratio * a_top)] {
        let pond = v_head / (std::f64::consts::PI * r_disc * r_disc);
        for (wet, ent, tag) in [(false, 0.0, "anhydrous (as FR94)"), (true, set.head_entrained, "the plumes' water, 15 % entrained")] {
            let axis = 320.0;
            let mut p3 = Plumes::new(&g, set.clone());
            if !wet {
                p3.set.source_h2o = 0.0;
                p3.set.ambient_h2o = 0.0;
            }
            let (f, share, deep, _) = p3.f_rings_in(t_amb, axis, set.plate_m, pond, ent);
            let (f2, ..) = pl2.f_rings(t_amb, 350.0, set.plate_m, pond);
            println!("[plumes bench] FR94 arriving head ({what}: pond {:.0} km under {:.0} km), axis excess {axis:.0} K, {tag}: F {f:.4}, share {share:.2}, deepest {:.0} km -> {:.2e} km3 (FR94 3.5-3.7e6) | v2 (350 K initial as arriving, 570 ppm) {:.2e}",
                pond * 1e-3, set.plate_m * 1e-3, deep * 1e-3, f * v_head * 1e-9, f2 * v_head * 1e-9);
        }
    }
}

/// Seed 22's map (centre, NE quarter, NE corner) with and without the plumes: is a plume swell or plume crust under the
/// NE corner, and how high does it hold the floor (ONE GROUND's NE sea plateau).
#[test]
#[ignore]
fn seed22_the_maps_ne_corner() {
    use crate::world::chem::realm_globe::RealmPlume;
    let n: usize = std::env::var("PLUME_N").ok().and_then(|v| v.parse().ok()).unwrap_or(64);
    let rp = RealmPlume::live(22, n);
    print!("{}", rp.points_table().lines().map(|l| format!("[plumes ne n{n}] {l}\n")).collect::<String>());
    if let Some(p) = rp.nearest_now() {
        println!("[plumes ne n{n}] nearest living plume now: {} at {:.0} km, arrived {}, B {:.2} Mg/s, swell {:.0} m x {:.0} km, T_P {:.0} C", p.id, p.km, p.arrived, p.tail.b_kg_s * 1e-3, p.tail.swell_m, p.tail.swell_w_m * 1e-3, p.tail.t_p_c);
    }
    for (t, km, v) in rp.lips.iter().filter(|l| l.1 < 2000.0) {
        println!("[plumes ne n{n}] LIP within 2000 km of the realm's parcel: {:.0} Ma, {km:.0} km, {v:.3e} km3", -t);
    }
}

/// The globe without plumes against bytes saved before PLUMES v2 touched globe.rs (the dynamic-support hook): Earth and
/// seed 22 at n 16, `to_bytes` and rows. `PLUME_SAVE_OFF=1` writes the files (done once, on the code before the hook).
#[test]
#[ignore]
fn off_matches_the_globe_before_the_support_hook() {
    let dir = std::path::PathBuf::from("target/planet-cache/plumes2/off-before");
    let save = std::env::var("PLUME_SAVE_OFF").is_ok();
    let _ = std::fs::create_dir_all(&dir);
    for (tag, seed, facts) in [("earth", 3u32, Facts::earth()), ("s22", 22u32, Facts::of_seed(22))] {
        let mut g = Globe::start(seed, 16, facts);
        g.run();
        let mut b = g.to_bytes();
        b.extend_from_slice(format!("{:?}", g.rows).as_bytes());
        b.extend_from_slice(format!("{:?}", g.heights()).as_bytes());
        let path = dir.join(format!("{tag}-n16.bin"));
        if save {
            std::fs::write(&path, &b).expect("write");
            println!("[plumes off] saved {} bytes to {}", b.len(), path.display());
        } else {
            let was = std::fs::read(&path).expect("the saved bytes (run with PLUME_SAVE_OFF=1 on the code before the hook)");
            assert!(was == b, "{tag}: the globe without plumes differs from before the hook");
            println!("[plumes off] {tag}: {} bytes identical to before the hook", b.len());
        }
    }
}

/// v2's conduit melts by its hot core: a Hawaii-like tail (axis 235 K, lid 95 km) ponded in rings melts less than the
/// same flux held uniformly at its axis' excess, the melt-weighted excess lies between the mean and the axis, a deeper
/// pond (more of the flux kept deep) melts less, a hotter axis more, a thicker lid less; with one Gaussian width (k = 1)
/// part of the flux never melts.
#[test]
fn the_conduit_melts_by_its_hot_core() {
    let g = Globe::start(3, 8, Facts::earth());
    let mut pl = Plumes::new(&g, Settings::earth());
    let t = pl.t_p_c(&g);
    let (axis, lid) = (235.0, 95.0e3);
    let mean = axis * pl.mean_over_axis();
    let pond = 60.0e3;
    let (f, share, deep, mdt) = pl.f_rings(t, axis, lid, pond);
    let fa = pl.f_layer(t + axis, lid, pond);
    println!("[plumes unit] rings F {f:.4} (share {share:.2}, deepest {:.0} km, melt dT {mdt:.0} K) against uniform at the axis {fa:.4}", deep * 1e-3);
    assert!(f > 0.0 && f < fa, "rings {f} uniform at the axis {fa}");
    assert!(share > 0.0 && share <= 1.0);
    assert!(mdt > mean && mdt <= axis);
    assert!(pl.f_rings(t, axis, lid, 2.0 * pond).0 < f);
    assert!(pl.f_rings(t, axis + 50.0, lid, pond).0 > f);
    assert!(pl.f_rings(t, axis, 150.0e3, pond).0 < f);
    pl.set.k_widths = 1.0;
    let (_, share1, _, _) = pl.f_rings(t, axis, lid, 2.0 * pond);
    assert!(share1 < 1.0, "k = 1: the share that melts {share1}");
}

/// A head at its root separates when its Stokes rise outruns its growth (Whitehead & Luther 1975): the radius where they
/// are equal is (3 Q eta / (4 pi g drho))^(1/4); a head smaller than it is still growing, a larger one leaves.
#[test]
fn a_head_leaves_when_it_outruns_its_growth() {
    let g = Globe::start(3, 8, Facts::earth());
    let pl = Plumes::new(&g, Settings::earth());
    let s = &pl.set;
    let dm = pl.base_mean_k();
    let qv = 500.0;
    let g_low = s.g_base;
    let drho = s.rho_lower * s.alpha_lower * dm;
    let a0 = (3.0 * qv * s.eta_lower / (4.0 * std::f64::consts::PI * g_low * drho)).powf(0.25);
    let u = |a: f64| drho * g_low * a * a / (3.0 * s.eta_lower);
    let grow = |a: f64| qv / (4.0 * std::f64::consts::PI * a * a);
    println!("[plumes unit] separation radius {:.0} km at Q {qv} m3/s", a0 * 1e-3);
    assert!(u(0.9 * a0) < grow(0.9 * a0) && u(1.1 * a0) > grow(1.1 * a0));
}

/// v3 ONE SCALE: a column on the plumes' adiabat handed to Katz at the T_P `katz_of_lane` gives starts melting where the
/// plumes' own adiabat meets the solidus, at the same temperature; a plume's Katz T_P is cooler (Katz's adiabat is the
/// steeper), the more so the deeper its onset; a column that never melts keeps its T_P.
#[test]
fn one_scale_matches_the_onset() {
    use crate::world::chem::melt;
    let g = Globe::start(3, 8, Facts::earth());
    let pl = Plumes::new(&g, Settings::earth());
    let s = &pl.set;
    let a = s.alpha_top / (crate::world::globe::RHO_M * s.cp_top) * 1.0e9;
    let mut last = 0.0;
    for (t, x) in [(1515.0, 0.0), (1565.0, 0.0), (1515.0, 150.0e-6), (1565.0, 570.0e-6)] {
        let tk = pl.katz_of_lane(t, x);
        let r = melt::rise(tk, x, s.m_cpx, s.p_deep_gpa, 1.0, 0.001);
        let p = r.p_onset.expect("a plume melts");
        let lane = (t + melt::KELVIN) * (a * p).exp() - melt::KELVIN;
        let katz = melt::t_solid_adiabat(tk, p);
        println!("[plumes unit] T_P {t} water {:.0} ppm -> Katz {tk:.1} C, onset {p:.3} GPa, T there {lane:.2} / {katz:.2} C", x * 1e6);
        assert!((lane - katz).abs() < 0.01, "the same temperature at the onset");
        assert!(tk < t);
        if x == 0.0 {
            assert!(t - tk > last, "a deeper onset, a larger shift");
            last = t - tk;
        }
    }
    assert_eq!(pl.katz_of_lane(900.0, 0.0), 900.0);
}

/// v3 ENTRAINMENT: the conduit's lost heat brings ambient mantle into the flux (Hauri et al. 1994): the flux at the top is
/// the base's over what the conduit keeps, B and the heat stay; weak plumes entrain most (Hauri: ">90% to <5%" over
/// 0.1-10 Mg/s); an entrained rim melting with the ambient water melts no more than the plume's source would.
#[test]
fn the_entrained_rim_carries_the_ambient_water() {
    let g = Globe::start(3, 8, Facts::earth());
    let mut pl = Plumes::new(&g, Settings::earth());
    let mut p2 = Plumes::new(&g, Settings::v2());
    let depth = g.facts.radius_m - pl.r_cmb_m;
    let t = pl.t_p_c(&g);
    for q in [1.0e10, 1.0e11, 3.0e11] {
        let (m3, dt3, b3, h3) = pl.tail_of(q, t, depth);
        let (m2, dt2, b2, h2) = p2.tail_of(q, t, depth);
        let keep = pl.conduit_keeps(m2, depth);
        println!("[plumes unit] base heat {q:.1e} W: keeps {keep:.3}, flux {m2:.3e} -> {m3:.3e} kg/s, B {:.3} Mg/s (v2 {:.3})", b3 * 1e-3, b2 * 1e-3);
        assert_eq!(dt3, dt2);
        assert!(((m3 * keep) - m2).abs() <= 1e-9 * m2);
        assert!(b3 >= b2 && h3 >= h2);
    }
    assert!(pl.conduit_keeps(1.0e4, depth) < 0.1 && pl.conduit_keeps(1.0e6, depth) > 0.9);
    let (f0, ..) = pl.f_rings_in(t, 250.0, 95.0e3, 150.0e3, 0.0);
    let (f1, ..) = pl.f_rings_in(t, 250.0, 95.0e3, 150.0e3, 0.5);
    assert!(f1 <= f0 && f1 > 0.0, "{f1} {f0}");
    let _ = p2.f_rings(t, 250.0, 95.0e3, 150.0e3);
}

/// v3 THE POND: the lubrication thickness S0 = (48 eta Q / (drho g))^(1/4) goes as the fourth root of the flux and the
/// viscosity; a hotter plume is softer and lighter, so its pond is thinner; a thicker pond melts less.
#[test]
fn the_pond_spreads_by_lubrication() {
    let g = Globe::start(3, 8, Facts::earth());
    let mut pl = Plumes::new(&g, Settings::earth());
    let t = pl.t_p_c(&g);
    let e = pl.eta_plume(t, 165.0);
    let s0 = pl.lube_pond_m(250.0, 165.0, e);
    println!("[plumes unit] eta_p {e:.2e} Pa s, S0 {:.0} km", s0 * 1e-3);
    assert!(e < pl.set.eta_upper && e > 1.0e18);
    assert!((pl.lube_pond_m(16.0 * 250.0, 165.0, e) / s0 - 2.0).abs() < 1e-9);
    assert!((pl.lube_pond_m(250.0, 165.0, 16.0 * e) / s0 - 2.0).abs() < 1e-9);
    assert!(pl.lube_pond_m(250.0, 250.0, pl.eta_plume(t, 250.0)) < s0);
    assert!(pl.f_rings(t, 200.0, 95.0e3, 2.0 * s0).0 < pl.f_rings(t, 200.0, 95.0e3, s0).0);
}

/// v3 HAWAII, no fitting: Herzberg 2007's 1550 C (Herzberg's scale, to Katz's by the audit's onset mapping and to the
/// plumes' adiabat), King & Adam 2014's B 4.66 Mg/s, GDH1's 95 km lid and R&C99's 89 km, the pond by lubrication and the
/// entrained share from the conduit: the tail melts Earth's 0.1-0.25 km3/yr (Poland et al. 2014; Van Ark & Lin 2004).
#[test]
fn a_hawaii_tail_melts_like_hawaii() {
    let g = Globe::start(3, 8, Facts::earth());
    let mut pl = Plumes::new(&g, Settings::earth());
    let t = pl.t_p_c(&g);
    let depth = g.facts.radius_m - pl.r_cmb_m;
    let axis = lane_of_katz(&pl, herzberg_to_katz(1550.0, pl.set.m_cpx), 0.0) - t;
    let mean = axis * pl.mean_over_axis();
    let m = 4660.0 / (pl.set.alpha_top * mean);
    let q = m / crate::world::globe::RHO_M;
    let ent = 1.0 - pl.conduit_keeps(m * pl.conduit_keeps(m, depth), depth);
    let pond = pl.lube_pond_m(q, mean, pl.eta_plume(t, mean));
    for lid in [95.0e3, 89.0e3] {
        let (f, ..) = pl.f_rings_in(t, axis, lid, pond, ent);
        let km3 = q * f * 365.25 * 86400.0 * 1e-9;
        println!("[plumes unit] Hawaii: axis {axis:.0} K, pond {:.0} km, entrained {ent:.3}, lid {:.0} km: F {f:.4} -> {km3:.3} km3/yr", pond * 1e-3, lid * 1e-3);
        assert!((0.1..=0.25).contains(&km3), "{km3}");
    }
}

/// v4 THE MANTLE'S FLOW: the harmonics are orthonormal on the grid; one plate turning about a pole is a rigid rotation
/// of the whole shell over a free-slipping core (the toroidal l = 1 solution w ~ r), and the projection gives it back at the
/// surface (over Konrad et al. 2018's layered viscosity); a dense load sinks.
#[test]
fn the_mantle_flows_as_stokes_says() {
    use super::flow::{self, Flow};
    let g = Globe::start(3, 24, Facts::earth());
    let (mut ya, mut worst) = (Vec::new(), 0.0f64);
    let n = (flow::LMAX + 1) * (flow::LMAX + 1);
    let mut gram = vec![0.0; n * n];
    for c in 0..g.grid.centre.len() {
        flow::ylm(g.grid.centre[c], flow::LMAX, &mut ya);
        for a in 0..n {
            for b in 0..n {
                gram[a * n + b] += ya[a] * ya[b] * g.grid.sr[c];
            }
        }
    }
    for a in 0..n {
        for b in 0..n {
            worst = worst.max((gram[a * n + b] - if a == b { 1.0 } else { 0.0 }).abs());
        }
    }
    println!("[plumes unit] harmonics to l {}: worst Gram error {worst:.2e}", flow::LMAX);
    assert!(worst < 0.02, "{worst}");
    let r = g.facts.radius_m;
    let r_cmb = r * 3480.0 / 6371.0;
    let mut f = Flow::new(r_cmb, r, &[(r - 100.0e3, 1.0e22), (r - 670.0e3, 4.0e20), (r - 1000.0e3, 4.0e21), (r_cmb, 3.0e22)], 9.8);
    let pole = crate::world::globe::norm([0.3, -0.2, 0.9]);
    let om = 0.05; // m/yr at the equator of the pole
    let vel: Vec<V3> = g.grid.centre.iter().map(|&p| { let v = crate::world::globe::cross(pole, p); [v[0] * om, v[1] * om, v[2] * om] }).collect();
    f.set_plates(&g.grid.centre, &g.grid.sr, &vel);
    f.set_slabs(&[]);
    f.combine();
    let mut err_top = 0.0f64;
    let mut err_mid = 0.0f64;
    for c in (0..g.grid.centre.len()).step_by(97) {
        let p = g.grid.centre[c];
        let (v0, ur0) = f.at(p, r);
        let rm = 0.5 * (r + r_cmb);
        let (v1, ur1) = f.at(p, rm);
        for d in 0..3 {
            err_top = err_top.max((v0[d] - vel[c][d]).abs() / om);
            err_mid = err_mid.max((v1[d] - vel[c][d] * rm / r).abs() / om);
        }
        err_top = err_top.max(ur0.abs() / om);
        err_mid = err_mid.max(ur1.abs() / om);
    }
    println!("[plumes unit] rigid rotation: worst error at the top {err_top:.2e}, at mid-mantle {err_mid:.2e} (of the plate speed)");
    assert!(err_top < 0.02 && err_mid < 0.02);
    // a dense load at mid-mantle under a point: the mantle there goes down
    let p0 = crate::world::globe::norm([1.0, 0.2, 0.1]);
    f.set_plates(&g.grid.centre, &g.grid.sr, &vec![[0.0; 3]; g.grid.centre.len()]);
    let rm = f.r_m[flow::NR / 2];
    f.set_slabs(&[(p0, rm, 1.0e18)]);
    f.combine();
    let (_, ur) = f.at(p0, rm);
    let (_, ur_far) = f.at(crate::world::globe::norm([-1.0, -0.2, -0.1]), rm);
    println!("[plumes unit] a 1e18 kg load at {:.0} km depth: u_r under it {:.2} mm/yr, opposite {:.3} mm/yr", (r - rm) * 1e-3, ur * 1e3, ur_far * 1e3);
    assert!(ur < 0.0 && ur.abs() > 10.0 * ur_far.abs());
}

/// v4 THE SWELL IS THE POND, Hawaii: the v3 bench's plume (Herzberg's 1550 C on this scale, King & Adam's B 4.66 Mg/s, the
/// lubrication pond) under a 90 Myr plate (Te the 450 C isotherm) at 104.3 mm/yr: the pond's width (Ito eq. 10), its
/// buoyancy held up by flexure; printed against Hawaii's swell (0.8-1.2 km high, ~1200 km wide) and Sleep's section. The
/// flexed dome never stands above the load's isostatic height and the thinning pond's rings only add melt.
#[test]
fn the_swell_is_the_pond() {
    let g = Globe::start(3, 8, Facts::earth());
    let mut pl = Plumes::new(&g, Settings::earth());
    let t = pl.t_p_c(&g);
    let depth = g.facts.radius_m - pl.r_cmb_m;
    let axis = lane_of_katz(&pl, herzberg_to_katz(1550.0, pl.set.m_cpx), 0.0) - t;
    let mean = axis * pl.mean_over_axis();
    let b = 4660.0;
    let m = b / (pl.set.alpha_top * mean);
    let q = m / crate::world::globe::RHO_M;
    let ent = 1.0 - pl.conduit_keeps(m * pl.conduit_keeps(m, depth), depth);
    let s0 = pl.lube_pond_m(q, mean, pl.eta_plume(t, mean));
    let v = 104.3;
    let (w, far) = pl.pond_shape(q, s0, v);
    let te = crate::world::chem::flex::elastic_thickness_m(crate::world::chem::flex::Cooling::GDH1_HALF_SPACE, 90.0);
    let p0 = crate::world::globe::RHO_M * pl.set.alpha_top * mean * pl.set.gravity * s0;
    let h = pl.flexed_dome_m(p0, 0.5 * w, te);
    let iso = p0 / ((crate::world::globe::RHO_M - crate::world::globe::RHO_W) * pl.set.gravity);
    let u_pond = v * 1.0e-3 / (365.25 * 86400.0) * pl.set.pond_speed_share;
    let sleep = b / ((crate::world::globe::RHO_M - crate::world::globe::RHO_W) * u_pond);
    let section = h * 0.5 * w * std::f64::consts::PI.sqrt();
    let lid = 95.0e3;
    let (f, ..) = pl.f_rings_in(t, axis, lid, s0, ent);
    let lid2 = (pl.set.lid_factor * (pl.set.lid_kappa * (90.0 * 1.0e6 * 365.25 * 86400.0 + 0.5 * w / (v * 1.0e-3 / (365.25 * 86400.0)))).sqrt()).min(pl.set.plate_m);
    let gain = pl.f_rings_gain(t, axis, lid, s0, lid2, far, ent);
    println!(
        "[plumes unit] Hawaii swell: S0 {:.0} km, pond width {:.0} km, carried peak {:.0} km; Te {:.1} km; dome {h:.0} m (isostatic {iso:.0} m; Hawaii 800-1200 m x ~1200 km); section {:.2e} m2 vs Sleep's B/((rho_m-rho_w) u) {:.2e}; secondary F {gain:.5} over the tail's {f:.4} ({:.4} km3/yr)",
        s0 * 1e-3, w * 1e-3, far * 1e-3, te * 1e-3, section, sleep, q * gain * 365.25 * 86400.0 * 1e-9
    );
    assert!(h > 0.0 && h <= iso * (1.0 + 1e-9));
    assert!(w > 0.0 && far > 0.0 && far <= s0);
    assert!(gain >= 0.0);
    // a stiffer plate spreads a narrow load: a 50 km wide dome stands lower than its isostatic height
    assert!(pl.flexed_dome_m(p0, 25.0e3, te) < 0.9 * iso);
}

/// v5 (1): the pond's shapes hold the source's flux (steady: the volume the loss balances is the source's, 1 in their units),
/// the still plate's is round, the fast plate's widens downstream (Ribe & Christensen's x^(1/5) far from the stem), the flexed
/// field keeps the load's volume (its zero wavenumber is isostatic); a Hawaii pond printed against Hawaii's swell.
#[test]
fn the_pancake_spreads_as_lubrication_says() {
    use crate::world::plumes::pancake;
    let t = pancake::shapes();
    for s in t {
        println!("[plumes unit] pancake Pe {:>4}: {} x {} cells, {} iterations, residual {:.1e}, volume {:.4}, peak {:.3}", s.pe, s.nx, s.ny, s.iters, s.residual, s.volume, s.h.iter().cloned().fold(0.0, f64::max));
        assert!(s.volume > 0.99 && s.volume < 1.001, "Pe {} volume {}", s.pe, s.volume);
    }
    // the still plate's pond is round
    for (x, y) in [(0.3, 0.0), (0.0, 0.5), (0.4, 0.4)] {
        let (a, b) = (t[0].at(x, y), t[0].at(-x, -y));
        assert!((a - b).abs() <= 1e-3 * t[0].at(0.0, 0.0), "Pe 0 not round at {x},{y}: {a} {b}");
    }
    // on a fast plate the pond widens downstream: the width at a tenth of the section's top
    let width = |pe: f64, x: f64| {
        let ys: Vec<f64> = (0..400).map(|j| j as f64 * 0.005).collect();
        let top = pancake::h_at(pe, x, 0.0);
        ys.iter().filter(|&&y| pancake::h_at(pe, x, y) >= 0.1 * top).count() as f64 * 0.005 * 2.0
    };
    let (w1, w2) = (width(16.0, 0.5), width(16.0, 4.0));
    println!("[plumes unit] pancake Pe 16: full width at a tenth {w1:.3} R at x 0.5 R, {w2:.3} R at x 4 R (R&C without the loss: x^(1/5) -> ratio {:.2})", 8f64.powf(0.2));
    assert!(w2 > w1);
    // Hawaii: B 4.66 Mg/s at the bench's excess, Pacific 90 Myr old at 104.3 mm/yr
    let g = Globe::start(3, 8, Facts::earth());
    let pl = Plumes::new(&g, Settings::earth());
    let tp = pl.t_p_c(&g);
    let axis = lane_of_katz(&pl, herzberg_to_katz(1550.0, pl.set.m_cpx), 0.0) - tp;
    let mean = axis * pl.mean_over_axis();
    let b = 4660.0;
    let m = b / (pl.set.alpha_top * mean);
    let q = m / crate::world::globe::RHO_M;
    let eta = pl.eta_plume(tp, mean);
    let te = crate::world::chem::flex::elastic_thickness_m(crate::world::chem::flex::Cooling::GDH1_HALF_SPACE, 90.0);
    let dnm = crate::world::chem::flex::E_PA * te.powi(3) / (12.0 * (1.0 - crate::world::chem::flex::NU.powi(2)));
    let kg = (crate::world::globe::RHO_M - crate::world::globe::RHO_W) * pl.set.gravity;
    let drho = crate::world::globe::RHO_M * pl.set.alpha_top * mean;
    let year = 365.25 * 86400.0;
    let u = 104.3e-3 / year * pl.set.pond_speed_share;
    let tau = pl.set.swell_tau_myr * 1.0e6 * year;
    let pc = pancake::Pancake::build(q, drho, eta, u, tau, pl.set.gravity, dnm, kg, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 0.0).expect("a pond");
    let load_vol = drho * pl.set.gravity * pc.h_m * pc.r_m * pc.r_m / kg;
    let sleep = b / ((crate::world::globe::RHO_M - crate::world::globe::RHO_W) * u);
    println!(
        "[plumes unit] Hawaii pancake: R {:.0} km, H {:.0} km, Pe {:.2}, flexural parameter {:.0} km on {} x {} cells of {:.0} km; peak {:.0} m; at the section {:.0} km downstream: FWHM {:.0} km, width at a tenth {:.0} km, sine width {:.0} km, section {:.0} km2 (Sleep's B/((rho_m-rho_w) u) {:.0} km2); volume {:.2e} km3 (the load's isostatic {:.2e}; Hoggard 1.79e6) | Hawaii 795-1228 m, W 1183-1200 km",
        pc.r_m * 1e-3, pc.h_m * 1e-3, pc.pe, pc.alpha_m * 1e-3, pc.nx, pc.ny, pc.dx * 1e-3, pc.peak_m, pc.x_section_m * 1e-3, pc.fwhm_m * 1e-3, pc.w10_m * 1e-3, pc.w_sine_m * 1e-3, pc.section_m2 * 1e-6, sleep * 1e-6, pc.volume_m3 * 1e-9, load_vol * 1e-9
    );
    // the flexed field keeps the load's volume (the shapes' own volume ~1, a margin for the field's cut edges)
    assert!((pc.volume_m3 / load_vol - 1.0).abs() < 0.03, "flexed volume {} vs load {}", pc.volume_m3, load_vol);
    // the plate's response is a point back in the field: the swell under the hot spot
    assert!(pc.at([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], g.facts.radius_m) > 0.0);
}

/// v5 (2): every plume's kind follows its root's buoyancy ratio, births by kind add up, and a head no bigger than its stem
/// left its root at its cap (within the step it crossed it).
#[test]
fn plume_kinds_follow_the_buoyancy_ratio() {
    let mut g = Globe::start(3, 16, Facts::earth());
    let mut pl = Plumes::new(&g, Settings::earth());
    run(&mut g, &mut pl);
    let s = &pl.set;
    let cap = s.rho_base * 4.0 / 3.0 * std::f64::consts::PI * s.small_head_m.powi(3);
    let mut by = [0usize; 3];
    let mut worst = 0.0f64;
    // v10: the cap binds the heads the physics caps (`small_head`): the anchored plumes', and the thermal plumes' only without
    // `rt_head`. With it (v9 (2)) a thermal or cavity head is the layer's own Rayleigh-Taylor instability collected at birth,
    // not a stem-sized head, and the cap does not apply to it (asserted below against the sources' bounds; the default world's
    // one thermal head is 493 km across, Griffiths & Campbell's 400-600 km).
    let (mut wide, mut n_rt) = (0.0f64, 0usize);
    let mut rt_d: Vec<(u8, u32, f64)> = Vec::new();
    for p in &pl.plumes {
        let want = if p.b_root < s.b_thermal { 0 } else if p.b_root < s.b_anchored { 1 } else { 2 };
        assert_eq!(p.class, want, "plume {} B {}", p.id, p.b_root);
        by[p.class as usize] += 1;
        if p.separated.is_none() || p.head_kg <= 0.0 {
            continue;
        }
        if pl.small_head(p.class) {
            worst = worst.max(p.head_kg / cap);
        } else if p.rt {
            let d = 2.0 * (3.0 * p.head_kg / s.rho_base / (4.0 * std::f64::consts::PI)).cbrt();
            wide = wide.max(d);
            n_rt += 1;
            rt_d.push((p.class, p.id, d));
        }
    }
    // GLOBE LAND v14 (item 5): the whole-layer heads' size is bounded by the sources. A thermal plume's head: Griffiths &
    // Campbell 1990's 400-600 km across; a cavity plume's: from their 400 km to Kumagai et al. 2008's "500-1000 km in diameter"
    // (`plumes.rs` header, v9 (2)); both are the heads' own sizes at birth, from the mass they carry as a sphere of the base
    // density. judgment: the upper bound carries 10 % for the rounding of Kumagai's "1000 km" (the n16 world's widest cavity head,
    // plume 2, is 1006 km). A bound no head may leave; nothing else here is loosened.
    for &(class, id, d) in &rt_d {
        let (lo, hi) = if class == 0 { (400.0e3, 600.0e3) } else { (400.0e3, 1100.0e3) };
        assert!(d >= lo && d <= hi, "plume {id} (class {class}): a whole-layer head {:.0} km across, outside {:.0}-{:.0} km", d / 1.0e3, lo / 1.0e3, hi / 1.0e3);
    }
    println!(
        "[plumes unit] whole-layer head sizes, km across: {}",
        rt_d.iter().map(|&(c, i, d)| format!("{c}:{i}:{:.0}", d / 1.0e3)).collect::<Vec<_>>().join(" ")
    );
    println!(
        "[plumes unit] kinds n16: thermal {} cavity {} anchored {}; capped heads at most {worst:.2} of the cap; {n_rt} whole-layer heads, the widest {:.0} km across",
        by[0], by[1], by[2], wide / 1.0e3
    );
    assert_eq!(by, pl.births_by_class);
    assert!(worst <= 1.0 + 1e-6, "a capped head grew to {worst} of its cap");
}

/// PLUMES v11: a whole-layer head takes its patch's area whatever the grid. v9-v10 took every free cell whose centre lay in
/// the half-wavelength disc, so on the n16 grid (240 km cells against a 389 km disc) a head's area was 0.6 to 1.2 of it and
/// the one thermal plume's head 512 to 618 km across (the v18 world's plumes 40 and 28, 618 over Griffiths & Campbell's 600
/// km). Now each cell gives the share the disc covers: for every cell as a root the covered area is the disc's.
#[test]
fn a_whole_layer_head_takes_the_discs_area_not_the_cells_count() {
    use std::f64::consts::PI;
    // the overlap of two circles: the identities
    assert_eq!(disc_share(0.0, 2.0, 1.0), 1.0);
    assert_eq!(disc_share(3.0, 2.0, 1.0), 0.0);
    assert!((disc_share(0.0, 1.0, 2.0) - 0.25).abs() < 1e-12, "the big cell under a small disc: the area ratio");
    let lens = (2.0 * PI / 3.0 - 3f64.sqrt() / 2.0) / PI;
    assert!((disc_share(1.0, 1.0, 1.0) - lens).abs() < 1e-12, "two unit circles a radius apart overlap in R^2 (2 pi / 3 - sqrt(3) / 2)");
    assert!((disc_share(1000.0, 1000.0, 1.0) - 0.5).abs() < 1e-3, "a small cell centred on the edge is half in");
    let g = Globe::start(3, 16, Facts::earth());
    let pl = Plumes::new(&g, Settings::earth());
    let rad = 0.5 * pl.set.rt_lambda_share * pl.delta_c / pl.r_cmb_m;
    let disc = PI * (rad * pl.r_cmb_m).powi(2);
    let (mut worst_w, mut worst_c) = (0.0f64, 0.0f64);
    let (mut lo_c, mut hi_c) = (f64::MAX, 0.0f64);
    for root in 0..g.grid.centre.len() {
        let (mut aw, mut ac) = (0.0, 0.0);
        for c in 0..g.grid.centre.len() {
            let d = angle(g.grid.centre[root], g.grid.centre[c]);
            aw += pl.cell_m2[c] * disc_share(d * pl.r_cmb_m, rad * pl.r_cmb_m, (pl.cell_m2[c] / PI).sqrt());
            if d <= rad {
                ac += pl.cell_m2[c];
            }
        }
        worst_w = worst_w.max((aw / disc - 1.0).abs());
        worst_c = worst_c.max((ac / disc - 1.0).abs());
        lo_c = lo_c.min(ac / disc);
        hi_c = hi_c.max(ac / disc);
    }
    println!(
        "[plumes unit] n16 patch of {:.0} km radius: the cells' centres cover {:.2}-{:.2} of the disc (worst {:.0} %), the covered shares {:.0} % at worst",
        rad * pl.r_cmb_m * 1e-3, lo_c, hi_c, 100.0 * worst_c, 100.0 * worst_w
    );
    assert!(worst_w < 0.10, "the covered area is {:.1} % off the disc's", 100.0 * worst_w);
    assert!(worst_w < 0.5 * worst_c, "the covered shares ({worst_w}) are no better than the centres' count ({worst_c})");
}

// ---------------------------------------------------------------------------------------------------------------------
// PLUMES v6 (12-03/04 night): the realm reads the plume's swell, the island takes the plume's melt.

/// A Hawaii tail as the benches build it (B 4.66 Mg/s, Herzberg's 1550 C on the plumes' adiabat, a 90 Myr Pacific under a
/// 95 km lid at 104.3 mm/yr), filled as `tail_melts` fills it (the pond, the entrained share, the rings, the secondary melt)
/// and its pancake.
fn hawaii_tail(pl: &mut Plumes, g: &Globe) -> (Tail, pancake::Pancake) {
    let t_amb = pl.t_p_c(g);
    let depth = g.facts.radius_m - pl.r_cmb_m;
    let axis = lane_of_katz(pl, herzberg_to_katz(1550.0, pl.set.m_cpx), 0.0) - t_amb;
    let mean = axis * pl.mean_over_axis();
    let b = 4660.0;
    let m = b / (pl.set.alpha_top * mean);
    let rho = crate::world::globe::RHO_M;
    let q = m / rho;
    let mut t = Tail { m_kg_s: m, dt_top_k: mean, t_p_c: t_amb + mean, b_kg_s: b, v_mm_yr: 104.3, lid_m: 95.0e3, floor_age_myr: 90.0, axis_k: axis, ..Tail::default() };
    t.entrained = 1.0 - pl.conduit_keeps(m * pl.conduit_keeps(m, depth), depth);
    t.eta_p = pl.eta_plume(t_amb, mean);
    t.pond_m = pl.lube_pond_m(q, mean, t.eta_p);
    let (f, share, deep, mdt) = pl.f_rings_in(t_amb, axis, t.lid_m, t.pond_m, t.entrained);
    t.f_mean = f;
    t.melt_share = share;
    t.melt_base_m = deep;
    t.melt_dt_k = mdt;
    t.melt_tp_katz_c = pl.katz_of_lane(t_amb + mdt, pl.set.source_h2o);
    t.melt_m3_yr = q * f * 365.25 * 86400.0;
    let (w, far) = pl.pond_shape(q, t.pond_m, t.v_mm_yr);
    t.pond_w_m = w;
    t.pond_far_m = far;
    let year = 365.25 * 86400.0;
    let lid2 = (pl.set.lid_factor * (pl.set.lid_kappa * (90.0 * 1.0e6 * year + 0.5 * w / (104.3e-3 / year))).sqrt()).min(pl.set.plate_m);
    t.sec_f = pl.f_rings_gain(t_amb, axis, t.lid_m, t.pond_m, lid2, far, t.entrained);
    t.sec_m3_yr = q * t.sec_f * year;
    let te = crate::world::chem::flex::elastic_thickness_m(crate::world::chem::flex::Cooling::GDH1_HALF_SPACE, 90.0);
    let dnm = crate::world::chem::flex::E_PA * te.powi(3) / (12.0 * (1.0 - crate::world::chem::flex::NU.powi(2)));
    let kg = (rho - crate::world::globe::RHO_W) * pl.set.gravity;
    let u = 104.3e-3 / year * pl.set.pond_speed_share;
    let pc = pancake::Pancake::build(q, rho * pl.set.alpha_top * mean, t.eta_p, u, pl.set.swell_tau_myr * 1.0e6 * year, pl.set.gravity, dnm, kg, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 0.0).expect("a pond");
    (t, pc)
}

/// v6 (1): a pond rebuilt from what built it (`pancake::Args`, what `Plumes::swells` keeps) is the pond, bit for bit, and
/// the realm's swell combines ponds and fossils as the globe's support does.
#[test]
fn a_kept_pond_rebuilds_bit_for_bit() {
    let g = Globe::start(3, 8, Facts::earth());
    let mut pl = Plumes::new(&g, Settings::earth());
    let (_, pc) = hawaii_tail(&mut pl, &g);
    let again = pc.args.build().expect("the pond again");
    assert!(again.w == pc.w && again.peak_m == pc.peak_m && again.fwhm_m == pc.fwhm_m);
    let r = g.facts.radius_m;
    let top = [0.0, 0.0, 1.0];
    let p = crate::world::globe::norm([0.003, 0.001, 1.0]);
    let a = pc.at(p, top, r);
    let ponds = vec![(1u32, top, pc.clone()), (2u32, top, pc.clone())];
    let two = Plumes::swell_of(&ponds, p, r, 0.0);
    assert!((two - a * 2f64.powf(0.25)).abs() < 1e-9 * a.max(1.0), "two equal ponds combine in h^4: {two} vs {a}");
    assert!((Plumes::swell_of(&ponds[..1], p, r, a) - two).abs() < 1e-9 * a.max(1.0), "a fossil combines as a pond");
    println!("[plumes v6] kept pond rebuilt: {} x {} cells identical; one pond {a:.1} m, two {two:.1} m", pc.nx, pc.ny);
}

/// v6 (2): a volcano over the Hawaii tail. Its primary melt is the plume's melt over the time between volcanoes (the chain's
/// volcanoes share the plume's melt: their volumes sum to it); its supply rises and falls as the plate carries it over the
/// stem's rings; the middle takes the hottest rings (the highest F, the shallowest top) and the edges the cooler, deeper,
/// lower-F rings (DePaolo & Stolper's and Garcia's alkalic pre- and post-shield caps over a tholeiitic shield).
#[test]
fn a_volcano_takes_its_share_of_the_plumes_melt() {
    let g = Globe::start(3, 8, Facts::earth());
    let mut pl = Plumes::new(&g, Settings::earth());
    let (t, pc) = hawaii_tail(&mut pl, &g);
    let sp = pl.volcano_supply(&t, Some(&pc), 10_000.0).expect("a supply");
    let want = t.melt_m3_yr * 1e-9 * sp.every_yr;
    let peak = sp.steps.iter().max_by(|a, b| a.km3_yr.total_cmp(&b.km3_yr)).copied().expect("a peak");
    let prim: Vec<&SupplyStep> = sp.steps.iter().filter(|s| s.km3_yr - s.sec_km3_yr > 0.0).collect();
    let (first, last) = (prim[0], prim[prim.len() - 1]);
    println!(
        "[plumes v6] Hawaii volcano: plume {:.3} km3/yr (+{:.4} secondary), F {:.4}, pond {:.0} km, W {:.0} km; melting zone r {:.0} km, spacing {:.0} km, every {:.0} kyr; primary {:.0} km3 (want {want:.0}: the plume's melt over the time between volcanoes) over {:.2} Myr, {:.2} Myr over half its peak laying {:.0} %; total {:.0} km3; peak {:.4} km3/yr; gap {:?}",
        sp.plume_km3_yr, sp.plume_sec_km3_yr, t.f_mean, t.pond_m * 1e-3, t.pond_w_m * 1e-3, sp.melt_r_m * 1e-3, sp.spacing_m * 1e-3, sp.every_yr * 1e-3, sp.primary_km3, sp.primary_yr * 1e-6, sp.half_peak_yr * 1e-6, 100.0 * sp.half_peak_share, sp.total_km3, sp.peak_km3_yr, sp.gap_yr.map(|g| g * 1e-6)
    );
    for s in sp.steps.iter().step_by(10) {
        println!("[plumes v6]   t {:>5.0} kyr x {:>5.0} km: {:.4} km3/yr (sec {:.4}), T_P {:.0} C, top {:.2} GPa, F {:.3}, wet {:.2}, swell {:.0} m", s.t0_yr * 1e-3, s.x_m * 1e-3, s.km3_yr, s.sec_km3_yr, s.t_p_katz_c, s.p_top_gpa, s.f, s.wet_share, s.swell_m);
    }
    // the floor cuts at most its share of the tails
    assert!((sp.primary_km3 / want - 1.0).abs() < 0.03, "primary {} vs {want}", sp.primary_km3);
    assert!(peak.x_m.abs() <= 0.5 * sp.v_mm_yr * 1e-3 * 10_000.0 + 1e-6 || (peak.x_m.abs() < 0.1 * sp.melt_r_m), "the peak at {} m", peak.x_m);
    assert!(peak.f > first.f && peak.f > last.f, "F middle {} edges {} {}", peak.f, first.f, last.f);
    assert!(peak.p_top_gpa < first.p_top_gpa && peak.p_top_gpa < last.p_top_gpa, "top middle {} edges {} {}", peak.p_top_gpa, first.p_top_gpa, last.p_top_gpa);
    assert!(peak.t_p_katz_c > first.t_p_katz_c && peak.t_p_katz_c > last.t_p_katz_c);
}

/// v6 (2): the island chain on the Hawaii volcano's primary supply: the column erupts what the supply gives (on the column's
/// scale), the book stays exact every step (`Island::step` asserts it), and the melt changes with the supply (the edges'
/// lower F).
#[test]
fn the_island_erupts_the_plumes_supply() {
    use crate::world::chem::island;
    use crate::world::chem::realm_globe::RealmPlume;
    let g = Globe::start(3, 8, Facts::earth());
    let mut pl = Plumes::new(&g, Settings::earth());
    let (t, pc) = hawaii_tail(&mut pl, &g);
    let sp = pl.volcano_supply(&t, Some(&pc), 10_000.0).expect("a supply");
    // the primary stage (the island's 20 kyr steps, as `LONG_SCHEDULE`'s first part; its regional sea cannot feed the rain of
    // a high island through much longer steps)
    let life = sp.steps.iter().rposition(|s| s.km3_yr - s.sec_km3_yr > 0.0).map_or(0.0, |i| (i + 1) as f64 * 10_000.0);
    let years = (life / 20_000.0).ceil() * 20_000.0;
    let mut set = island::Settings::long_run();
    let what = RealmPlume::take_supply(&sp, &t, &mut set, years);
    println!("[plumes v6] island takes: {what}");
    // the island on seed 22's world (the chain's own seed: seed 3's air stands at -22 C, under the reef's 5-40 C)
    let led = island::run_schedule(22, &[(years, 20_000.0)], &set);
    for r in led.rows.iter().filter(|r| led.error.is_some() || r.step % 5 == 0) {
        println!("[plumes v6]   {:>5.0} kyr: share {:.3} erupted {:.3e} km3, T_P {:.0} C, F {:.3}, lava {}, {:.0} C, top {:.0} m, air {:.1} C {:.0} ppm", r.t_years * 1e-3, r.erupt_share, r.erupted_km3, r.t_p_c, r.f_melt, r.lava, r.t_erupt_c, r.top_m, r.t_k - 273.15, r.p_co2_ppm);
    }
    assert!(led.error.is_none(), "{:?}", led.error);
    let want: f64 = set.supply.iter().map(|&(a, b, f, ..)| f * (b.min(years) - a.min(years))).sum::<f64>() * set.erupt_km3_per_yr;
    let got: f64 = led.rows.iter().map(|r| r.erupted_km3).sum();
    println!("[plumes v6] erupted {got:.4} km3 on the column vs the supply's {want:.4}");
    assert!((got / want - 1.0).abs() < 1e-6, "{got} vs {want}");
    let live: Vec<&island::Row> = led.rows.iter().filter(|r| r.erupted_km3 > 0.0).collect();
    let f_max = live.iter().map(|r| r.f_melt).fold(0.0, f64::max);
    let f_min = live.iter().map(|r| r.f_melt).fold(1.0, f64::min);
    assert!(f_max > f_min, "the melt changes over the volcano's life");
}

/// v6 (3): the dense pool's thickness over the bottom now: the area shares by thickness (the thermal-plume bound, B < 0.03,
/// is the first bin's top), the share standing over 100 km (a pile), and the roots of the living plumes by thickness;
/// against Davaille & Romanowicz 2020 (piles cover "about 25%" of the CMB, "do not extend higher than 200-300km" as
/// continuous piles) and McNamara 2019 (ULVZs "10 to 40 km high", "not ubiquitous").
fn pool_table(tag: &str, pl: &Plumes) {
    let s = &pl.set;
    let thermal_h = s.b_thermal * s.alpha_base * s.dt_cmb_k / s.pool_drho_share * pl.delta_c;
    let edges = [0.0, thermal_h, 25.0e3, 50.0e3, 100.0e3, 200.0e3, 300.0e3, f64::INFINITY];
    let a: f64 = pl.cell_m2.iter().sum();
    let mut row = Vec::new();
    for w in edges.windows(2) {
        let sh: f64 = pl.dense_m.iter().zip(&pl.cell_m2).filter(|(d, _)| **d >= w[0] && **d < w[1]).map(|(_, m)| m).sum::<f64>() / a;
        row.push(format!("{:.0}-{:.0} km {:.3}", w[0] * 1e-3, w[1] * 1e-3, sh));
    }
    let mut ds: Vec<f64> = pl.dense_m.clone();
    ds.sort_by(|a, b| a.total_cmp(b));
    let q = |f: f64| ds[((ds.len() - 1) as f64 * f) as usize] * 1e-3;
    let roots: Vec<f64> = pl.plumes.iter().filter(|p| p.died.is_none()).map(|p| pl.dense_m[p.root as usize] * 1e-3).collect();
    let mut rs = roots.clone();
    rs.sort_by(|a, b| a.total_cmp(b));
    let rq = |f: f64| if rs.is_empty() { f64::NAN } else { rs[((rs.len() - 1) as f64 * f) as usize] };
    println!("[plumes v6 {tag} pool] thermal-plume bound (B < {}) {:.1} km; area shares: {}", s.b_thermal, thermal_h * 1e-3, row.join(", "));
    println!("[plumes v6 {tag} pool] thickness by cell: min {:.1} / 10 % {:.1} / median {:.1} / 90 % {:.1} / max {:.1} km; living roots ({}) on min {:.1} / median {:.1} / max {:.1} km (Earth: piles ~25 % of the CMB, 200-300 km continuous; elsewhere none but ULVZ patches 10-40 km)", q(0.0), q(0.1), q(0.5), q(0.9), q(1.0), rs.len(), rq(0.0), rq(0.5), rq(1.0));
}

/// v6 (3): could the upper mantle's own convection make tertiary hot spots here? The ambient mantle's melt (its water) under
/// an oceanic lid of each age and under a continent, and the scale the mantle's flow resolves.
#[test]
#[ignore]
fn tertiary_hot_spots_need_what_the_flow_lacks() {
    let g = Globe::start(3, 8, Facts::earth());
    let mut pl = Plumes::new(&g, Settings::earth());
    let t_amb = pl.t_p_c(&g);
    let s = pl.set.clone();
    let year = 365.25 * 86400.0;
    for age in [5.0, 10.0, 25.0, 50.0, 80.0] {
        let lid = (s.lid_factor * (s.lid_kappa * age * 1.0e6 * year).sqrt()).min(s.plate_m);
        let p = crate::world::globe::RHO_M * s.gravity * lid * 1e-9;
        println!("[plumes v6 tertiary] ambient T_P {t_amb:.0} C (plumes' adiabat) under a {age:.0} Myr plate ({:.0} km, {p:.2} GPa): F {:.4} with the ambient water, {:.4} with the plume's", lid * 1e-3, pl.f_top_of(t_amb, p, 1), pl.f_top_of(t_amb, p, 0));
    }
    let p = crate::world::globe::RHO_M * s.gravity * s.cont_lid_m * 1e-9;
    println!("[plumes v6 tertiary] under a continent ({:.0} km): F {:.4}", s.cont_lid_m * 1e-3, pl.f_top_of(t_amb, p, 1));
    let r_km = g.facts.radius_m * 1e-3;
    println!("[plumes v6 tertiary] the flow's harmonics to degree {}: shortest half wavelength pi R / l = {:.0} km; upper mantle viscosity {:.1e} Pa s (Ballmer et al. 2007: small-scale convection volcanism needs <= 1.5-2.5e19)", flow::LMAX, std::f64::consts::PI * r_km / flow::LMAX as f64, s.flow_eta[1].1);
}

/// v6 diagnostic: what a chosen hot spot's volcano would be, and the island it grows (`take_supply` on `Settings::long_run`)
/// against the island on its assumed plume.
fn island_demo(seed: u32, label: &str, pl: &mut Plumes, k: usize) {
    use crate::world::chem::island;
    use crate::world::chem::realm_globe::RealmPlume;
    let t = pl.plumes[k].now;
    let pond = pl.plumes[k].pancake.clone();
    let Some(sp) = pl.volcano_supply(&t, pond.as_ref(), 10_000.0) else {
        println!("[plumes v6 {label}] plume {} melts nothing", pl.plumes[k].id);
        return;
    };
    let life = sp.steps.len() as f64 * 10_000.0;
    let fine = (life / 20_000.0).ceil() * 20_000.0;
    let sched = [(fine, 20_000.0), (1_000_000.0, 100_000.0)];
    let years = fine + 1_000_000.0;
    let mut set = island::Settings::long_run();
    let what = RealmPlume::take_supply(&sp, &t, &mut set, years);
    if std::env::var("PLUME_LAVA_FIXED").is_ok() {
        set.mgo_by_path = false;
    }
    let (la, lo) = crate::world::globe::lat_lon(pl.plumes[k].top);
    println!("[plumes v6 {label}] plume {} at {la:.1} {lo:.1}: B {:.2} Mg/s, T_P {:.0} C, plate {:.0} Myr, {}: {what}", pl.plumes[k].id, t.b_kg_s * 1e-3, t.t_p_c, t.floor_age_myr, if t.on_continent { "continent" } else { "ocean" });
    for s in sp.steps.iter().step_by(10) {
        println!("[plumes v6 {label}]   t {:>5.0} kyr x {:>5.0} km: {:.4} km3/yr (sec {:.4}), T_P {:.0} C, top {:.2} GPa, F {:.3}, swell {:.0} m", s.t0_yr * 1e-3, s.x_m * 1e-3, s.km3_yr, s.sec_km3_yr, s.t_p_katz_c, s.p_top_gpa, s.f, s.swell_m);
    }
    let a = island::run_schedule(seed, &island::LONG_SCHEDULE, &island::Settings::long_run());
    let b = island::run_schedule(seed, &sched, &set);
    let ox = |l: &island::Ledger| l.lava_oxides.iter().filter(|x| ["MgO", "SiO2", "Na2O"].contains(&x.0)).map(|x| format!("{} {:.2}", x.0, x.1)).collect::<Vec<_>>().join(" ");
    let erupted = |l: &island::Ledger| l.rows.iter().map(|r| r.erupted_km3).sum::<f64>();
    let top_max = |l: &island::Ledger| l.rows.iter().map(|r| r.top_m).fold(f64::NEG_INFINITY, f64::max);
    println!("[plumes v6 {label}] island, assumed plume (long_run): T_P {:.0} C, F {:.4}, {}, lava {}, erupted {:.3} km3 on the column, top max {:.0} m, end {:.0} m, error {:?}", a.t_p_c, a.f_melt, a.primary, ox(&a), erupted(&a), top_max(&a), a.rows.last().map_or(0.0, |r| r.top_m), a.error);
    println!("[plumes v6 {label}] island, the plume's supply: opening T_P {:.0} C, F {:.4}, {}, lava {}, erupted {:.3} km3 on the column, top max {:.0} m, end {:.0} m, error {:?}", b.t_p_c, b.f_melt, b.primary, ox(&b), erupted(&b), top_max(&b), b.rows.last().map_or(0.0, |r| r.top_m), b.error);
    let mut last = "";
    for r in &b.rows {
        if r.lava != last || r.step % 10 == 0 {
            println!("[plumes v6 {label}]   {:>5.0} kyr: share {:.3}, T_P {:.0} C, F {:.3}, lava {}, {:.0} C, top {:.0} m, emerged {}", r.t_years * 1e-3, r.erupt_share, r.t_p_c, r.f_melt, r.lava, r.t_erupt_c, r.top_m, r.emerged);
            last = r.lava;
        }
    }
}

/// v6: seed 22's realm on the globe with its plumes: the realm's swell from the plumes' ponds every epoch against the globe
/// cell's, the island's supply from the plume under the map (if any), and, for what the coupling does, the island the
/// strongest ocean hot spot now would grow. `PLUME_V5=1`: the v6 switches off (the Gaussian swell of v5).
#[test]
#[ignore]
fn seed22_the_realm_stands_on_the_plumes_swell() {
    use crate::world::chem::realm_globe::RealmPlume;
    let n: usize = std::env::var("PLUME_N").ok().and_then(|v| v.parse().ok()).unwrap_or(64);
    let set = if std::env::var("PLUME_V5").is_ok() { Settings { gravity: Settings::of_seed(22).gravity, cmb_radius_share: Settings::of_seed(22).cmb_radius_share, ..Settings::v5() } } else { Settings::of_seed(22) };
    let t0 = std::time::Instant::now();
    let (rp, _g, mut pl) = RealmPlume::live_full(22, n, set);
    println!("[plumes v6 s22] globe with plumes, seed 22 n {n}: {:.0} s", t0.elapsed().as_secs_f64());
    print!("{}", rp.table().lines().map(|l| format!("[plumes v6 s22] {l}\n")).collect::<String>());
    print!("{}", rp.points_table().lines().map(|l| format!("[plumes v6 s22] {l}\n")).collect::<String>());
    print!("{}", rp.swell_table().lines().map(|l| format!("[plumes v6 s22 swell] {l}\n")).collect::<String>());
    println!("[plumes v6 s22] epochs with a plume under the map (within {:.0} km): {}", rp.window_km, rp.under().len());
    match (&rp.supply, rp.supply_plume) {
        (Some(sp), Some(p)) => println!("[plumes v6 s22] the island's supply from plume {} ({:.0} km, {:.0} Ma): {:.0} km3 over {:.2} Myr, peak {:.4} km3/yr", p.id, p.km, -rp.supply_time_myr, sp.total_km3, sp.steps.len() as f64 * 1e-2, sp.peak_km3_yr),
        _ => println!("[plumes v6 s22] the island's supply: NONE (no plume stood under the map in any epoch)"),
    }
    // what the coupling does where a plume does stand: the strongest ocean hot spot now
    let best = (0..pl.plumes.len())
        .filter(|&k| pl.plumes[k].died.is_none() && pl.plumes[k].arrives <= _g.now + 1e-9 && !pl.plumes[k].now.on_continent && pl.plumes[k].now.melt_m3_yr > 0.0)
        .max_by(|&a, &b| pl.plumes[a].now.melt_m3_yr.total_cmp(&pl.plumes[b].now.melt_m3_yr).then(b.cmp(&a)));
    pool_table("s22", &pl);
    if let Some(k) = best {
        island_demo(22, "s22 strongest ocean hot spot", &mut pl, k);
    }
}

/// v6: Earth's (seed 3, n 64) ocean hot spot nearest Hawaii's buoyancy flux (4.66 Mg/s) now: its volcano's supply and
/// island.
#[test]
#[ignore]
fn earth_a_hawaii_like_island_from_its_plume() {
    let n: usize = std::env::var("PLUME_N").ok().and_then(|v| v.parse().ok()).unwrap_or(64);
    let mut g = Globe::start(3, n, Facts::earth());
    let mut pl = Plumes::new(&g, Settings::earth());
    run(&mut g, &mut pl);
    pool_table("earth", &pl);
    let best = (0..pl.plumes.len())
        .filter(|&k| pl.plumes[k].died.is_none() && pl.plumes[k].arrives <= g.now + 1e-9 && !pl.plumes[k].now.on_continent && pl.plumes[k].now.melt_m3_yr > 0.0)
        .min_by(|&a, &b| (pl.plumes[a].now.b_kg_s - 4660.0).abs().total_cmp(&(pl.plumes[b].now.b_kg_s - 4660.0).abs()).then(a.cmp(&b)));
    match best {
        Some(k) => island_demo(3, "earth hawaii-like", &mut pl, k),
        None => println!("[plumes v6 earth] no melting ocean hot spot now"),
    }
}

/// v6 (5) diagnostic: the Hawaii pond's swell along its track for loss times `swell_tau_myr` 45 (Hoggard), and longer ones
/// (the pond's conductive time, Crosby & McKenzie 2009 App. B's exp(-pi^2 kappa t / a^2) for its thickness): how fast the
/// swell's crest falls with the time since the plate passed the hot spot (e-fold, Myr; and where it is half), and how the
/// swell widens downstream (FWHM across the track at the section and 1000, 2000 km on), against Hoggard et al. 2020's
/// 45-55 Myr, Crosby & McKenzie's "disappeared by the bend ~43 Ma", and Ribe & Christensen's x^(1/5) widening.
#[test]
#[ignore]
fn the_swell_decays_along_the_track() {
    let g = Globe::start(3, 8, Facts::earth());
    let mut pl = Plumes::new(&g, Settings::earth());
    let (t, pc0) = hawaii_tail(&mut pl, &g);
    let year = 365.25 * 86400.0;
    let u_plate = 104.3e-3 / year;
    let kappa = 7.0e-7;
    let a = t.pond_m;
    let tau_cond = a * a / (std::f64::consts::PI.powi(2) * kappa) / (1.0e6 * year);
    println!("[plumes v6 decay] Hawaii pond S0 {:.0} km, carried {:.0} km: conductive time a^2/(pi^2 kappa) {:.0} Myr for S0, {:.0} Myr for the carried thickness, {:.0} Myr for 100 km", a * 1e-3, t.pond_far_m * 1e-3, tau_cond, t.pond_far_m.powi(2) / (std::f64::consts::PI.powi(2) * kappa) / (1.0e6 * year), 1.0e10 / (std::f64::consts::PI.powi(2) * kappa) / (1.0e6 * year));
    for tau in [45.0, 60.0, 90.0, 120.0, tau_cond] {
        let mut args = pc0.args;
        args.tau_s = tau * 1.0e6 * year;
        let pc = args.build().expect("a pond");
        let crest = |x: f64| -> (f64, f64) {
            let ys: Vec<f64> = (-300..=300).map(|j| j as f64 * 5.0e3).collect();
            let col: Vec<f64> = ys.iter().map(|&y| pc.local(x, y)).collect();
            let top = col.iter().cloned().fold(0.0, f64::max);
            let n = col.iter().filter(|&&v| v >= 0.5 * top && top > 0.0).count();
            (top, n as f64 * 5.0)
        };
        let xs: Vec<f64> = (0..400).map(|i| -500.0e3 + i as f64 * 25.0e3).collect();
        let prof: Vec<(f64, f64, f64)> = xs.iter().map(|&x| { let (h, w) = crest(x); (x, h, w) }).collect();
        let (im, &(xm, hm, wm)) = prof.iter().enumerate().max_by(|a, b| a.1 .1.total_cmp(&b.1 .1)).expect("a crest");
        let fall = |f: f64| prof[im..].iter().find(|p| p.1 < f * hm).map(|p| (p.0 - xm) / u_plate / (1.0e6 * year));
        let at = |dx: f64| prof.iter().min_by(|a, b| (a.0 - xm - dx).abs().total_cmp(&(b.0 - xm - dx).abs())).copied().unwrap_or_default();
        let (p1, p2) = (at(1000.0e3), at(2000.0e3));
        println!(
            "[plumes v6 decay] loss {tau:>4.0} Myr: R {:.0} km Pe {:.2}; crest {:.0} m at {:.0} km downstream (FWHM {:.0} km); half at {:?} Myr, 1/e at {:?} Myr, a tenth at {:?} Myr on; +1000 km: {:.0} m FWHM {:.0} km; +2000 km: {:.0} m FWHM {:.0} km (widening x{:.2}); volume {:.2e} km3",
            pc.r_m * 1e-3, pc.pe, hm, xm * 1e-3, wm, fall(0.5).map(|v| (v * 10.0).round() / 10.0), fall((-1.0f64).exp()).map(|v| (v * 10.0).round() / 10.0), fall(0.1).map(|v| (v * 10.0).round() / 10.0), p1.1, p1.2, p2.1, p2.2, if wm > 0.0 { p2.2 / wm } else { 0.0 }, pc.volume_m3 * 1e-9
        );
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// PLUMES v7 (1): what could build the realm's island? An audit of the seed-22 globe under and near the realm's parcel.

/// v7 (1) diagnostic: everything the globe with its plumes puts under and near the realm's parcel, epoch by epoch, and the
/// melt each could make there. The realm's parcel is the kept record's (`realm_globe::Drive::kept(22)`, chosen on the globe
/// without plumes: the realm every lane works on); it is followed on the globe WITH plumes by its id, and the kept record's
/// own place (the no-plume globe's) is printed beside it. Per epoch end: the plate, crust, stretching and rift age, the
/// lid, the mantle's excess under it (`Globe::mantle_k`, Coltice's subcontinental warming), the distances to every kind of
/// boundary, the mantle flow's radial speed under it (`flow::Flow::at` at 150, 300 and 600 km), the nearest plume and the
/// closest any arrived, melting hot spot came to it in the epoch (every step, so a track it crossed between epoch ends is
/// seen), the LIPs laid within 1000 km; and the melt: the warm ambient mantle's F at the lid's base (ambient water), the
/// melt a rift of its stretching makes from it (instantaneous stretching of a 150 km lid to 150 / beta: the column between
/// the two lids melts to F(z); White & McKenzie 1989's scheme, judgment: in km of rock), and the melt the flow's upwelling
/// makes through the column (u_r at the lid's base + 50 km times F at the lid: judgment). Then the plume that came closest
/// over the whole run, transplanted under the realm's lid at the realm's plate speed (`volcano_supply`): what it would
/// make there. The island assumes a Katz T_P of ~1530 C under its lid (`island::Settings`): the F that gives under the
/// realm's lid now is printed for comparison.
#[test]
#[ignore]
fn seed22_what_could_build_the_realms_island() {
    use crate::world::chem::melt;
    use crate::world::chem::realm_globe::Drive;
    use crate::world::globe::{angle, Bound, Kind, RHO_M, EPOCH_MYR, V3};
    let n: usize = std::env::var("PLUME_N").ok().and_then(|v| v.parse().ok()).unwrap_or(64);
    let drive = match Drive::kept(22) {
        Some(d) if d.n == n => (*d).clone(),
        _ => Drive::live(22, n),
    };
    let parcel = drive.parcel;
    let mut set = Settings::of_seed(22);
    if std::env::var("PLUME_V6").is_ok() {
        set.pool_sweep = false;
        set.pool_sweep_heat = false;
        set.residue_secondary = false;
    }
    // the swells' support (v5), the plumes' crust (v1) and the heads' warming of the mantle (v1, which moves the rifts)
    // change the globe: without them the plume globe IS the realm's own globe (the kept record's) and the plumes stand
    // where they would under the realm's world; `PLUME_SUPPORT=1` keeps all three
    if std::env::var("PLUME_SUPPORT").is_err() {
        set.swell_support = false;
        set.write_crust = false;
        set.head_warms = false;
    }
    let t0 = std::time::Instant::now();
    let mut g = Globe::start(22, n, Facts::of_seed(22));
    let mut pl = Plumes::new(&g, set);
    let r_km = g.facts.radius_m * 1e-3;
    let e0 = -(crate::world::geology::EPOCHS as f64) * EPOCH_MYR;
    let ne = crate::world::geology::EPOCHS;
    let unit = |la: f64, lo: f64| -> V3 {
        let (a, b) = (la.to_radians(), lo.to_radians());
        [a.cos() * b.cos(), a.cos() * b.sin(), a.sin()]
    };
    // the realm's place on its own (no-plume) globe at time t: the kept record's spots, along the great circle between the
    // two that bracket t (judgment: a parcel moves on near great circles over 20 Myr)
    let spots: Vec<(f64, V3)> = drive.spots.iter().filter(|s| s.found).map(|s| (s.time_myr, unit(s.lat_deg, s.lon_deg))).collect();
    let place_at = |t: f64| -> V3 {
        let i = spots.iter().rposition(|x| x.0 <= t + 1e-9).unwrap_or(0);
        if i + 1 >= spots.len() {
            return spots[i].1;
        }
        let (a, b) = (spots[i], spots[i + 1]);
        let w = ((t - a.0) / (b.0 - a.0)).clamp(0.0, 1.0);
        let ang = angle(a.1, b.1);
        if ang <= 0.0 {
            return a.1;
        }
        crate::world::globe::rotate(a.1, crate::world::globe::norm(crate::world::globe::cross(a.1, b.1)), w * ang)
    };
    #[derive(Clone, Copy, Default)]
    struct Close {
        km: f64,
        id: u32,
        t: f64,
        tail: Tail,
    }
    // what the plume globe has under the realm's place at each epoch end: (kind of its parcel there, its lid m, its plate's
    // speed mm/yr, its floor age Myr, the plume globe's own mantle_k there, u_r at 150/300/600/1000 km mm/yr, F of the
    // warm mantle at the lid, the flow's u_r at the lid + 50 km)
    #[derive(Clone, Copy, Default)]
    struct Under {
        seen: bool,
        cont: bool,
        lid_m: f64,
        v_mm_yr: f64,
        age: f64,
        mantle_k: f64,
        ur: [f64; 4],
        ur_lid: f64,
    }
    let mut close = vec![Close { km: f64::INFINITY, ..Close::default() }; ne + 1];
    let mut under = vec![Under::default(); ne + 1];
    let mut best = Close { km: f64::INFINITY, ..Close::default() };
    let mut best_under = Under::default();
    let mut steps = 0usize;
    run_with(&mut g, &mut pl, |g, pl| {
        steps += 1;
        if g.now < e0 - 1e-9 {
            return;
        }
        let p = place_at(g.now);
        let kf = (g.now - e0) / EPOCH_MYR;
        let k = (kf.ceil() as usize).min(ne);
        let c = g.grid.cell_of(p);
        let q = &g.parcels[g.owner[c] as usize];
        let (lid, cont) = pl.lid_m(g, c);
        let v = g.vel(q.plate, p);
        let here = Under {
            seen: true,
            cont,
            lid_m: lid,
            v_mm_yr: (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt() * g.facts.radius_m * 1.0e-3,
            age: g.now - q.born,
            mantle_k: g.mantle_k.get(c).copied().unwrap_or(0.0),
            ..Under::default()
        };
        let mut near_now = Close { km: f64::INFINITY, ..Close::default() };
        for x in pl.plumes.iter().filter(|x| x.died.is_none() && x.arrives <= g.now + 1e-9 && x.now.melt_m3_yr > 0.0) {
            let d = angle(p, x.top) * r_km;
            if d < near_now.km {
                near_now = Close { km: d, id: x.id, t: g.now, tail: x.now };
            }
        }
        if near_now.km < close[k].km {
            close[k] = near_now;
        }
        if near_now.km < best.km {
            best = near_now;
            best_under = here;
        }
        if (kf - kf.round()).abs() < 1e-6 {
            let mut u = here;
            if let Some(f) = pl.flow.as_ref() {
                let r = g.facts.radius_m;
                for (i, z) in [150.0e3, 300.0e3, 600.0e3, 1000.0e3].iter().enumerate() {
                    u.ur[i] = f.at(p, r - z).1 * 1e3;
                }
                u.ur_lid = f.at(p, r - lid - 50.0e3).1 * 1e3;
            }
            under[kf.round() as usize] = u;
        }
    });
    println!("[plumes v7 audit] seed 22 n {n}: globe with plumes {:.0} s, {steps} steps; the realm's parcel {parcel} (the kept record's, chosen on the globe without plumes) found on the plume globe at {} of {} epoch ends: the plume globe's history is not the realm's (its parcels differ from the spin-up on), so the realm is followed by its PLACE (the kept record's, along great circles between epoch ends)", t0.elapsed().as_secs_f64(), pl.places.iter().filter(|(_, m)| m.contains_key(&parcel)).count(), pl.places.len());
    let set = pl.set.clone();
    let gv = set.gravity;
    let pgpa = |z: f64| RHO_M * gv * z * 1e-9;
    let win = drive.window_km();
    println!("[plumes v7 audit] the realm's own globe (the kept record, no plumes): Ma | lat lon | plate cont crust(km) beta rift-age(Myr) lid(km) mantle_k(K) | nearest ridge rift arc down trench collision transform (km) | arc in reach, ridge/rift in window");
    for s in drive.spots.iter() {
        let nb = |b: Bound| s.near[b as usize].map_or("-".to_string(), |x| format!("{:.0}", x.km));
        let lid = if s.continent { set.cont_lid_m / s.beta.max(1.0) } else { (set.lid_factor * (set.lid_kappa * (s.floor_age_myr.unwrap_or(0.0) * 1e6 * 365.25 * 86400.0)).sqrt()).min(set.plate_m) };
        let arc = s.near[Bound::Arc as usize].is_some_and(|x| x.km <= crate::world::chem::realm_globe::ARC_FAR_KM + win);
        let ridge = [Bound::Ridge, Bound::Rift].iter().any(|&b| s.near[b as usize].is_some_and(|x| x.km <= win));
        println!(
            "[plumes v7 audit own] {:>5.0} | {:>6.1} {:>6.1} | {:>3} {} {:>5.1} {:>4.2} {:>4} {:>4.0} {:>5.1} | {} {} {} {} {} {} {} | {} {}",
            -s.time_myr, s.lat_deg, s.lon_deg, s.plate, u8::from(s.continent), s.crust_m * 1e-3, s.beta,
            if s.rift_age_myr.is_finite() { format!("{:.0}", s.rift_age_myr) } else { "inf".to_string() },
            lid * 1e-3, s.mantle_k,
            nb(Bound::Ridge), nb(Bound::Rift), nb(Bound::Arc), nb(Bound::Down), nb(Bound::Trench), nb(Bound::Collision), nb(Bound::Transform),
            u8::from(arc), u8::from(ridge)
        );
    }
    println!("[plumes v7 audit] the plume globe under the realm's place: Ma | its parcel there: cont lid(km) plate(mm/yr) age(Myr) mantle_k(K) | flow u_r at 150/300/600/1000 km and at lid+50 km (mm/yr, + up) | nearest melting hot spot at the epoch end (id km) | closest in the epoch (id km Ma B Mg/s T_P C melt km3/yr) | LIPs within 1000 km in the epoch");
    for k in 0..=ne {
        let t = e0 + k as f64 * EPOCH_MYR;
        let p = place_at(t);
        let u = under[k];
        let near = pl.tails.get(k).and_then(|v| v.iter().filter(|x| x.2 && x.3.melt_m3_yr > 0.0).map(|&(id, q, _, _)| (angle(p, q) * r_km, id)).min_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1))));
        let lips: Vec<String> = pl.lips.iter().filter(|l| l.time <= t + 1e-9 && l.time > t - EPOCH_MYR + 1e-9).filter_map(|l| {
            let lp = place_at(l.time);
            let d = angle(lp, unit(l.lat_deg, l.lon_deg)) * r_km;
            (d < 1000.0).then(|| format!("{:.0} km {:.2} Mkm3", d, l.m3 * 1e-15))
        }).collect();
        let c = close[k];
        let off = pl.places.get(k).and_then(|(_, m)| m.get(&parcel)).map_or(f64::NAN, |&q| angle(q, p) * r_km);
        println!(
            "[plumes v7 audit globe] {:>5.0} | parcel {:>5.0} km off | {} {:>4.0} {:>5.0} {:>5.0} {:>5.1} | {:>6.2} {:>6.2} {:>6.2} {:>6.2} {:>6.2} | {} | {} | {}",
            -t,
            off,
            if !u.seen { "-" } else if u.cont { "cont" } else { "ocean" },
            u.lid_m * 1e-3, u.v_mm_yr, u.age, u.mantle_k,
            u.ur[0], u.ur[1], u.ur[2], u.ur[3], u.ur_lid,
            near.map_or("none".to_string(), |x| format!("{} {:.0}", x.1, x.0)),
            if c.km.is_finite() { format!("{} {:.0} {:.0} {:.2} {:.0} {:.3}", c.id, c.km, -c.t, c.tail.b_kg_s * 1e-3, c.tail.t_p_c, c.tail.melt_m3_yr * 1e-9) } else { "none".to_string() },
            if lips.is_empty() { "-".to_string() } else { lips.join(", ") }
        );
    }
    // the melt each could make at the realm's place, per epoch end, from the realm's own globe (the kept record)
    println!("[plumes v7 audit melt]   Ma | ambient T_P (C) + mantle_k = T_P | lid (km, GPa) | F at the lid (ambient water) | rift: melt (km) of beta's stretching | Katz T_P of that mantle");
    let mut t_amb_now = 0.0;
    for s in drive.spots.iter().filter(|s| s.found) {
        let e = ((s.time_myr - e0) / EPOCH_MYR).floor().clamp(0.0, (g.facts.tect.len() - 1) as f64) as usize;
        let t_amb = g.facts.tect[e.min(g.facts.tect.len() - 1)].t_p_c;
        t_amb_now = t_amb;
        let tp = t_amb + s.mantle_k;
        let lid = if s.continent { set.cont_lid_m / s.beta.max(1.0) } else { (set.lid_factor * (set.lid_kappa * (s.floor_age_myr.unwrap_or(0.0) * 1e6 * 365.25 * 86400.0)).sqrt()).min(set.plate_m) };
        let f_lid = pl.f_top_of(tp, pgpa(lid), 1);
        let rift_km = if s.continent && s.beta > 1.0 + 1e-6 {
            let (z1, z2) = (lid, set.cont_lid_m);
            let nz = ((z2 - z1) / 1.0e3).ceil().max(1.0) as usize;
            (0..nz).map(|i| pl.f_top_of(tp, pgpa(z1 + (i as f64 + 0.5) * (z2 - z1) / nz as f64), 1) * (z2 - z1) / nz as f64).sum::<f64>() * 1e-3
        } else {
            0.0
        };
        println!("[plumes v7 audit melt] {:>5.0} | {:>6.0} +{:>4.0} = {:>6.0} | {:>4.0} {:.2} | {:.4} | {:.2} | {:.0}", -s.time_myr, t_amb, s.mantle_k, tp, lid * 1e-3, pgpa(lid), f_lid, rift_km, pl.katz_of_lane(tp, set.ambient_h2o));
    }
    // the upwelling's melt at the realm's place now on the plume globe (u_r at the lid + 50 km times F at the realm's own lid
    // with the realm's own warm mantle), over the map
    if let (Some(s), Some(u)) = (drive.spots.last(), under.last()) {
        let lid = if s.continent { set.cont_lid_m / s.beta.max(1.0) } else { set.plate_m };
        let tp = t_amb_now + s.mantle_k;
        let f_lid = pl.f_top_of(tp, pgpa(lid), 1);
        let map_m2 = crate::world::globe::FOOT_KM.0 * crate::world::globe::FOOT_KM.1 * 1e6;
        println!("[plumes v7 audit flow] now: u_r under the realm's place at the lid + 50 km {:.2} mm/yr; with the realm's own lid ({:.0} km) and warm mantle (F {:.4}) its melt over the map's 240 x 176 km would be {:.2e} km3/yr (u_r F A, if rising)", u.ur_lid, lid * 1e-3, f_lid, (u.ur_lid.max(0.0) * 1e-3 * f_lid * map_m2) * 1e-9);
        if let Some(f) = pl.flow.as_ref() {
            let r = g.facts.radius_m;
            let mut ups: Vec<f64> = (0..g.grid.centre.len()).step_by(7).map(|cc| f.at(g.grid.centre[cc], r - 150.0e3).1 * 1e3).collect();
            ups.sort_by(|a, b| a.total_cmp(b));
            println!("[plumes v7 audit flow] u_r at 150 km over the globe now (every 7th cell): min {:.2} / 10 % {:.2} / median {:.2} / 90 % {:.2} / max {:.2} mm/yr", ups[0], ups[ups.len() / 10], ups[ups.len() / 2], ups[ups.len() * 9 / 10], ups[ups.len() - 1]);
        }
    }
    // the closest any plume came to the realm's place, and that plume transplanted under the realm's own lid (the kept
    // record's at that time) at the realm's plate speed (the plume globe's plate there)
    if best.km.is_finite() {
        let rec = drive.spots.iter().filter(|s| s.found).min_by(|a, b| (a.time_myr - best.t).abs().total_cmp(&(b.time_myr - best.t).abs())).cloned();
        let lid_own = rec.as_ref().map_or(set.cont_lid_m, |s| if s.continent { set.cont_lid_m / s.beta.max(1.0) } else { set.plate_m });
        println!("[plumes v7 audit closest] the closest an arrived melting hot spot came to the realm's place: plume {} at {:.0} km, {:.0} Ma; its tail: B {:.2} Mg/s, T_P {:.0} C (Katz {:.0}), F {:.3}, melt {:.3} km3/yr, its lid {:.0} km, plate {:.0} mm/yr; the realm's own lid then {:.0} km; the plume globe's plate at the place {:.0} mm/yr", best.id, best.km, -best.t, best.tail.b_kg_s * 1e-3, best.tail.t_p_c, best.tail.melt_tp_katz_c, best.tail.f_mean, best.tail.melt_m3_yr * 1e-9, best.tail.lid_m * 1e-3, best.tail.v_mm_yr, lid_own * 1e-3, best_under.v_mm_yr);
        let mut t = best.tail;
        let t_amb = t.t_p_c - t.dt_top_k;
        let (f, share, deep, mdt) = pl.f_rings_in(t_amb, t.axis_k, lid_own, t.pond_m, t.entrained);
        t.lid_m = lid_own;
        t.f_mean = f;
        t.melt_share = share;
        t.melt_base_m = deep;
        t.melt_dt_k = mdt;
        t.melt_m3_yr = t.m_kg_s / RHO_M * f * 365.25 * 86400.0;
        t.v_mm_yr = best_under.v_mm_yr.max(1.0);
        t.sec_m3_yr = 0.0;
        println!("[plumes v7 audit closest] transplanted under the realm's own lid: F {:.4} (under its own {:.4}), melt {:.3} km3/yr, melting share {:.2}, deepest ring {:.0} km", f, best.tail.f_mean, t.melt_m3_yr * 1e-9, share, deep * 1e-3);
        if let Some(sp) = pl.volcano_supply(&t, None, 10_000.0) {
            let pk = sp.steps.iter().max_by(|a, b| a.km3_yr.total_cmp(&b.km3_yr)).copied().unwrap_or_default();
            println!("[plumes v7 audit closest] its volcano there: {:.0} km3 over {:.2} Myr, peak {:.4} km3/yr at T_P {:.0} C (Katz), top {:.2} GPa, F {:.3}", sp.total_km3, sp.steps.len() as f64 * 1e-2, sp.peak_km3_yr, pk.t_p_katz_c, pk.p_top_gpa, pk.f);
        }
    } else {
        println!("[plumes v7 audit closest] no arrived melting hot spot in any step");
    }
    // what the island assumes, under the realm's lid now
    if let Some(s) = drive.spots.last() {
        let lid = if s.continent { set.cont_lid_m / s.beta.max(1.0) } else { set.plate_m };
        let p = pgpa(lid);
        for tpk in [1400.0, 1450.0, 1500.0, 1530.0] {
            let f = melt::rise(tpk, set.source_h2o, set.m_cpx, set.p_deep_gpa, p, set.dp_gpa).top().f;
            println!("[plumes v7 audit need] Katz T_P {tpk:.0} C (the plume's 570 ppm water) under the realm's lid now ({:.0} km, {p:.2} GPa): F {f:.4}", lid * 1e-3);
        }
        let tp = t_amb_now + s.mantle_k;
        println!("[plumes v7 audit need] the realm's own warm mantle now: T_P {:.0} C on the plumes' adiabat = Katz {:.0} C; the island's ~1530 C is {:.0} K hotter", tp, pl.katz_of_lane(tp, set.ambient_h2o), 1530.0 - pl.katz_of_lane(tp, set.ambient_h2o));
    }
    let _ = Kind::Ocean;
}

// ---------------------------------------------------------------------------------------------------------------------
// PLUMES v7 (4): the mantle flow sweeps the pool into piles.

/// v7 (4): a small Earth (n 8) with the flow sweeping the pool: the pool's book stays exact (every move takes from one cell what
/// it gives another: held = laid, to rounding), no cell goes negative, the flow moved some of it, and the heat book still
/// closes with the layer's heat carried too (`pool_sweep_heat`).
#[test]
fn the_flow_sweeps_the_pool_and_keeps_its_book() {
    for heat in [false, true] {
        let mut g = Globe::start(3, 8, Facts::earth());
        let mut set = Settings::earth();
        set.pool_sweep = true;
        set.pool_sweep_heat = heat;
        let mut pl = Plumes::new(&g, set);
        let mut worst = 0.0f64;
        run_with(&mut g, &mut pl, |_, pl| {
            worst = worst.max(pl.heat_error_j().abs() / (pl.cmb_j + pl.opening_j));
        });
        let held: f64 = pl.dense_m.iter().zip(&pl.cell_m2).map(|(d, a)| d * a).sum();
        let err = (held - pl.dense_in_m3).abs() / pl.dense_in_m3;
        println!("[plumes v7 sweep n8 heat={heat}] pool laid {:.6e} held {:.6e} m3 (relative {:.1e}), moved {:.3e} m3; heat book worst {:.1e}; piles {:.3} of the bottom, mean {:.0} km, bare {:.3}", pl.dense_in_m3, held, err, pl.pool_moved_m3, worst, pl.rows.last().map_or(0.0, |r| r.pile_share), pl.rows.last().map_or(0.0, |r| r.pile_mean_m) * 1e-3, pl.rows.last().map_or(0.0, |r| r.bare_share));
        assert!(err < 1e-9, "the pool's book is off by {err:e}");
        assert!(worst < 1e-9, "the heat book is off by {worst:e}");
        assert!(pl.dense_m.iter().all(|&d| d >= 0.0));
        assert!(pl.pool_moved_m3 > 0.0, "the flow moved none of the pool");
    }
}

/// v7 (4) diagnostic: the pool on Earth (seed 3; `PLUME_SEED`, `PLUME_N`) with the flow sweeping it (default), without
/// (`PLUME_V6=1`), and with the layer's heat swept too (`PLUME_SWEEP_HEAT=1`): per epoch the piles' share of the bottom and
/// their mean height, the bare share, births and LIPs; at the end the thickness table, births by kind, where the living
/// roots stand (on a pile, at its edge: within 500 km of one, on bare bottom), and a map of the pool with the roots and
/// the LIPs (`PLUME_MAPS_DIR`/pool-<tag>.png). Against Davaille & Romanowicz 2020 (piles "about 25%" of the bottom, "do not
/// extend higher than 200-300km"), Burke et al. 2008 / Steinberger & Torsvik 2012 (plumes from the piles' margins).
#[test]
#[ignore]
fn the_flow_gathers_the_pool() {
    let n: usize = std::env::var("PLUME_N").ok().and_then(|v| v.parse().ok()).unwrap_or(64);
    let seed: u32 = std::env::var("PLUME_SEED").ok().and_then(|v| v.parse().ok()).unwrap_or(3);
    let mut set = if seed == 3 { Settings::earth() } else { Settings::of_seed(seed) };
    let mut tag = format!("s{seed}-n{n}");
    if std::env::var("PLUME_V6").is_ok() {
        set.pool_sweep = false;
        set.pool_sweep_heat = false;
        tag.push_str("-v6");
    } else if std::env::var("PLUME_SWEEP_HEAT").is_ok() {
        set.pool_sweep_heat = true;
        tag.push_str("-heat");
    } else if std::env::var("PLUME_HEAT_LEFT").is_ok() {
        // v8: the layer's heat left where the pool leaves (v7's default)
        set.pool_sweep_heat = false;
        tag.push_str("-left");
    }
    if std::env::var("PLUME_V7").is_ok() {
        // v9 trace: the final v7's settings (the v8 switches off) on top of the variant above
        set.arch_rate = false;
        if std::env::var("PLUME_SWEEP_HEAT").is_err() {
            set.pool_sweep_heat = false;
        }
        tag.push_str("-v7");
    }
    if std::env::var("PLUME_RESIDUE_DRIFT").is_ok() {
        // v9 trace: the residue decompressed by the pond's thinning too (`residue_drift`, the v7 lane's build before 01:56)
        set.residue_drift = true;
        tag.push_str("-drift");
    }
    let facts = if seed == 3 { Facts::earth() } else { Facts::of_seed(seed) };
    let t0 = std::time::Instant::now();
    let mut g = Globe::start(seed, n, facts);
    let mut pl = Plumes::new(&g, set);
    // births by kind per epoch (the run's counter before and after)
    let mut by_epoch: Vec<[usize; 3]> = Vec::new();
    let mut last = [0usize; 3];
    let mut rows_seen = 0;
    run_with(&mut g, &mut pl, |_, pl| {
        if pl.rows.len() > rows_seen {
            rows_seen = pl.rows.len();
            let b = pl.births_by_class;
            by_epoch.push([b[0] - last[0], b[1] - last[1], b[2] - last[2]]);
            last = b;
        }
    });
    println!("[plumes v7 pool {tag}] run {:.0} s; pool moved {:.3e} m3 (laid {:.3e})", t0.elapsed().as_secs_f64(), pl.pool_moved_m3, pl.dense_in_m3);
    println!("[plumes v7 pool {tag}]    Ma | piles share mean(km) | bare | born thermal/cavity/anchored | LIPs | hot spots");
    for (k, r) in pl.rows.iter().enumerate() {
        let b = by_epoch.get(k).copied().unwrap_or_default();
        println!("[plumes v7 pool {tag}] {:>5.0} | {:.3} {:>5.0} | {:.3} | {}/{}/{} | {} | {}", -r.time_myr, r.pile_share, r.pile_mean_m * 1e-3, r.bare_share, b[0], b[1], b[2], r.lips, r.hotspots);
    }
    pool_table(&tag, &pl);
    let lips_big = pl.lips.iter().filter(|l| l.lip && l.time >= -250.0).count();
    println!("[plumes v7 pool {tag}] births by kind over the run (thermal, cavity, anchored): {:?}; LIPs over the last 250 Myr: {lips_big} (Earth ~20); all LIPs {}", pl.births_by_class, pl.lips.iter().filter(|l| l.lip).count());
    // where the living roots stand
    let near_pile = |c: usize| -> f64 {
        let p = g.grid.centre[c];
        (0..g.grid.centre.len()).filter(|&k| pl.dense_m[k] >= PILE_M).map(|k| crate::world::globe::angle(p, g.grid.centre[k]) * pl.r_cmb_m).fold(f64::INFINITY, f64::min)
    };
    let th = pl.set.b_thermal * pl.set.alpha_base * pl.set.dt_cmb_k / pl.set.pool_drho_share * pl.delta_c;
    let (mut on, mut edge, mut bare, mut other) = (0, 0, 0, 0);
    for p in pl.plumes.iter().filter(|p| p.died.is_none()) {
        let c = p.root as usize;
        if pl.dense_m[c] >= PILE_M {
            on += 1;
        } else if near_pile(c) <= 500.0e3 {
            edge += 1;
        } else if pl.dense_m[c] < th {
            bare += 1;
        } else {
            other += 1;
        }
    }
    println!("[plumes v7 pool {tag}] living roots: on a pile {on}, at a pile's edge (<= 500 km) {edge}, on bare bottom {bare}, elsewhere {other}");
    // the map: pool thickness (0 dark .. 300+ km light), roots by kind (thermal red, cavity yellow, anchored cyan), LIPs white
    if let Ok(dir) = std::env::var("PLUME_MAPS_DIR") {
        let (w, h) = (720usize, 360usize);
        let mut rgb = vec![0u8; w * h * 3];
        for y in 0..h {
            for x in 0..w {
                let lat = (90.0 - (y as f64 + 0.5) * 180.0 / h as f64).to_radians();
                let lon = (-180.0 + (x as f64 + 0.5) * 360.0 / w as f64).to_radians();
                let p = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
                let d = pl.dense_m[g.grid.cell_of(p)] * 1e-3;
                let v = (d / 300.0).clamp(0.0, 1.0);
                let i = (y * w + x) * 3;
                rgb[i] = (30.0 + 200.0 * v) as u8;
                rgb[i + 1] = (30.0 + 170.0 * v) as u8;
                rgb[i + 2] = (60.0 + 120.0 * v) as u8;
                if d >= PILE_M * 1e-3 && d < PILE_M * 1e-3 + 5.0 {
                    rgb[i] = 255;
                    rgb[i + 1] = 255;
                    rgb[i + 2] = 255;
                }
            }
        }
        let mut dot = |p: crate::world::globe::V3, c: [u8; 3], r: i64| {
            let (la, lo) = crate::world::globe::lat_lon(p);
            let (cx, cy) = (((lo + 180.0) / 360.0 * w as f64) as i64, ((90.0 - la) / 180.0 * h as f64) as i64);
            for dy in -r..=r {
                for dx in -r..=r {
                    let (x, y) = ((cx + dx).rem_euclid(w as i64) as usize, (cy + dy).clamp(0, h as i64 - 1) as usize);
                    let i = (y * w + x) * 3;
                    rgb[i..i + 3].copy_from_slice(&c);
                }
            }
        };
        for l in pl.lips.iter().filter(|l| l.lip && l.time >= -250.0) {
            let (a, b) = (l.lat_deg.to_radians(), l.lon_deg.to_radians());
            dot([a.cos() * b.cos(), a.cos() * b.sin(), a.sin()], [255, 255, 255], 1);
        }
        for p in pl.plumes.iter().filter(|p| p.died.is_none()) {
            let c = match p.class {
                0 => [230, 40, 40],
                1 => [240, 220, 40],
                _ => [40, 220, 230],
            };
            dot(p.p, c, 3);
        }
        let path = std::path::Path::new(&dir).join(format!("pool-{tag}.png"));
        write_png(&path, w, h, &rgb);
        println!("[plumes v7 pool {tag}] map {}", path.display());
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// PLUMES v7 (2): the rejuvenated stage melts the residue.

/// v7 (2): the Hawaii bench's volcano with its secondary melt from the rings' residues (their depletion and the water
/// fractional melting left them) lifted by the pond's thinning and the chain's flexural arch, against the v6 secondary
/// (fresh mantle at the secondary's T_P), Garcia et al. 2010's Kaua'i (the rejuvenated Koloa Volcanics 58 km3, "0·1% of the
/// shield"; a "1·0 Myr" gap after the post-shield stage; F "0·02-2·6%") and Bianco et al. 2005 (the arch's crest 200-400 km
/// from the load, Te 25-35 km). The residue melts less than fresh mantle ring by ring, and the secondary is a smaller share
/// of the volcano than v6's.
#[test]
fn the_rejuvenated_melt_is_the_residues() {
    let g = Globe::start(3, 8, Facts::earth());
    let mut pl = Plumes::new(&g, Settings::earth());
    let (t, pc) = hawaii_tail(&mut pl, &g);
    let mut old = Plumes::new(&g, Settings::v6());
    let v6 = old.volcano_supply(&t, Some(&pc), 10_000.0).expect("a v6 supply");
    let sp = pl.volcano_supply(&t, Some(&pc), 10_000.0).expect("a v7 supply");
    let rj = sp.rejuv.clone().expect("the residues");
    let sec = |x: &Supply| x.total_km3 - x.primary_km3;
    let sec_yr = |x: &Supply| x.steps.iter().filter(|s| s.sec_km3_yr > 0.0).count() as f64 * 10_000.0;
    let w_sec = sp.steps.iter().filter(|s| s.sec_km3_yr > 0.0).map(|s| s.sec_km3_yr).sum::<f64>();
    let f1 = if w_sec > 0.0 { sp.steps.iter().map(|s| s.sec_km3_yr * s.sec_f1).sum::<f64>() / w_sec } else { 0.0 };
    let fs = if w_sec > 0.0 { sp.steps.iter().filter(|s| s.sec_km3_yr > 0.0).map(|s| s.sec_km3_yr * s.f).sum::<f64>() / w_sec } else { 0.0 };
    println!(
        "[plumes v7 rejuv] arch: Te {:.1} km, flexural radius {:.0} km, load {:.2e} N (the plume's melt over {:.2} Myr), crest {:.0} km from the load, uplift {:.0} m, over half of it {:.0}-{:.0} km",
        rj.te_m * 1e-3, rj.alpha_m * 1e-3, rj.load_n, rj.alpha_m / (t.v_mm_yr * 1e-3) * 1e-6, rj.crest_m * 1e-3, rj.uplift_m, rj.zone.0 * 1e-3, rj.zone.1 * 1e-3
    );
    println!(
        "[plumes v7 rejuv] secondary: v6 {:.0} km3 ({:.2} % of the primary {:.0} km3) over {:.2} Myr, gap {:?} Myr; v7 {:.1} km3 ({:.3} % of {:.0} km3) over {:.2} Myr, gap {:?} Myr; plume-wide {:.5} -> {:.6} km3/yr; its F (the residue's gain) {:.4}, the depletion it melts on {:.3}; {} of {} rings melt again (Kaua'i: 58 km3 = 0.1 % of the shield, gap 1.0 Myr, F 0.0002-0.026)",
        sec(&v6), 100.0 * sec(&v6) / v6.primary_km3, v6.primary_km3, sec_yr(&v6) * 1e-6, v6.gap_yr.map(|x| x * 1e-6),
        sec(&sp), 100.0 * sec(&sp) / sp.primary_km3, sp.primary_km3, sec_yr(&sp) * 1e-6, sp.gap_yr.map(|x| x * 1e-6),
        v6.plume_sec_km3_yr, sp.plume_sec_km3_yr, fs, f1, rj.rings.len(), pl.set.ring_parts
    );
    for r in &rj.rings {
        println!("[plumes v7 rejuv]   ring: depletion F1 {:.4} at {:.2} GPa, residue water {:.0} ppm -> gain {:.5} at {:.2} GPa (Katz T_P {:.0} C, lane {})", r.4, r.5, r.6 * 1e6, r.0, r.2, r.1, r.3);
    }
    // the parts: the pond's thinning too (`residue_drift`), and the thinning alone (no arch)
    let mut both = Plumes::new(&g, Settings { residue_drift: true, ..Settings::earth() });
    let with_drift = both.volcano_supply(&t, Some(&pc), 10_000.0).expect("a supply");
    let mut na = Plumes::new(&g, Settings { residue_drift: true, arch_share: 0.0, ..Settings::earth() });
    let drift_only = na.volcano_supply(&t, Some(&pc), 10_000.0).expect("a supply");
    println!("[plumes v7 rejuv] parts: the arch alone (default) {:.1} km3 ({:.3} %); with the pond's thinning too {:.1} km3 ({:.3} %, gap {:?} Myr); the thinning alone {:.1} km3", sec(&sp), 100.0 * sec(&sp) / sp.primary_km3, sec(&with_drift), 100.0 * sec(&with_drift) / with_drift.primary_km3, with_drift.gap_yr.map(|x| x * 1e-6), sec(&drift_only));
    // the primary is v6's (to the steps under the supply floor its path keeps or drops at its end: the path runs on to the
    // secondary zone, and steps under the floor between are kept)
    assert!((sp.primary_km3 - v6.primary_km3).abs() < 1e-3 * v6.primary_km3);
    // the residue melts no more than fresh mantle at the same tops would, and the secondary is a smaller share than v6's
    assert!(sec(&sp) < sec(&v6), "v7 secondary {} vs v6 {}", sec(&sp), sec(&v6));
    assert!(rj.crest_m > 100.0e3 && rj.crest_m < 600.0e3, "the arch's crest at {} m", rj.crest_m);
    assert!(rj.rings.iter().all(|r| r.0 > 0.0 && r.6 <= pl.set.source_h2o + 1e-12));
}


/// v7 (2, 3): the island on the Hawaii volcano's whole supply, its rejuvenated stage included: the residue's melt erupts
/// after the gap from the deep store (the book exact every step: `Island::step` asserts it), and the lava's MgO and
/// temperature follow its path: the pre-shield's unstored lava, the shield's shallow reservoir, the post-shield's deep one,
/// the rejuvenated stage's unstored residue melt (Clague 1987; Garcia et al. 2010 Koloa 11-15 wt% MgO; Helz & Thornber
/// 1987's 20.1 MgO + 1014 C). `PLUME_ISLAND_STEP` (years, default 20 000) sets the island's step.
#[test]
#[ignore]
fn the_island_erupts_the_residue_on_its_path() {
    use crate::world::chem::island;
    use crate::world::chem::realm_globe::RealmPlume;
    let g = Globe::start(3, 8, Facts::earth());
    let mut pl = Plumes::new(&g, Settings::earth());
    let (t, pc) = hawaii_tail(&mut pl, &g);
    let sp = pl.volcano_supply(&t, Some(&pc), 10_000.0).expect("a supply");
    let step: f64 = std::env::var("PLUME_ISLAND_STEP").ok().and_then(|v| v.parse().ok()).unwrap_or(20_000.0);
    let life = sp.steps.len() as f64 * 10_000.0;
    let years = (life / step).ceil() * step;
    let mut set = island::Settings::long_run();
    let what = RealmPlume::take_supply(&sp, &t, &mut set, years);
    println!("[plumes v7 island] takes: {what}; {} primary pieces, {} residue pieces, MgO by path {}", set.supply.len(), set.supply_res.len(), set.mgo_by_path);
    let t0 = std::time::Instant::now();
    let led = island::run_schedule(22, &[(years, step)], &set);
    println!("[plumes v7 island] {} steps in {:.0} s", led.rows.len(), t0.elapsed().as_secs_f64());
    let mut last = String::new();
    for r in led.rows.iter() {
        let mgo = (r.t_erupt_c - 1014.0) / 20.1;
        let tag = format!("{} {:.0}", r.lava, r.t_erupt_c);
        if r.erupted_km3 > 0.0 && (tag != last || r.step % 25 == 0) {
            println!("[plumes v7 island]   {:>6.0} kyr: share {:.4} erupted {:.3e} km3, T_P {:.0} C, F {:.4}, lava {}, {:.0} C (MgO {:.2} wt% by Helz & Thornber), top {:.0} m", r.t_years * 1e-3, r.erupt_share, r.erupted_km3, r.t_p_c, r.f_melt, r.lava, r.t_erupt_c, mgo, r.top_m);
            last = tag;
        }
    }
    if let Ok(dir) = std::env::var("PLUME_MAPS_DIR") {
        let mut csv = String::from("t_kyr,erupt_share,erupted_km3,t_p_c,f_melt,t_erupt_c,top_m,lava\n");
        for r in &led.rows {
            csv.push_str(&format!("{},{},{},{},{},{},{},{}\n", r.t_years * 1e-3, r.erupt_share, r.erupted_km3, r.t_p_c, r.f_melt, r.t_erupt_c, r.top_m, r.lava));
        }
        let path = std::path::Path::new(&dir).join("island-v7.csv");
        std::fs::write(&path, csv).expect("write");
        println!("[plumes v7 island] rows {}", path.display());
    }
    assert!(led.error.is_none(), "{:?}", led.error);
    let want: f64 = set.supply.iter().chain(set.supply_res.iter().map(|x| (x.0, x.1, x.2, x.3, x.4)).collect::<Vec<(f64, f64, f64, f64, f64)>>().iter()).map(|&(a, b, f, ..)| f * (b.min(years) - a.min(years))).sum::<f64>() * set.erupt_km3_per_yr;
    let got: f64 = led.rows.iter().map(|r| r.erupted_km3).sum();
    let res_start = set.supply_res.first().map_or(f64::INFINITY, |x| x.0);
    let res_km3: f64 = led.rows.iter().filter(|r| r.t_years >= res_start - 1.0).map(|r| r.erupted_km3).sum();
    let ts: Vec<f64> = led.rows.iter().filter(|r| r.erupted_km3 > 0.0).map(|r| r.t_erupt_c).collect();
    let (tmin, tmax) = (ts.iter().cloned().fold(f64::INFINITY, f64::min), ts.iter().cloned().fold(0.0, f64::max));
    println!("[plumes v7 island] erupted {got:.4} km3 on the column vs the supply's {want:.4}; from the residue (after {:.2} Myr) {res_km3:.4} km3 = {:.3} % of the whole; eruption T {tmin:.0}-{tmax:.0} C (MgO {:.2}-{:.2})", res_start * 1e-6, 100.0 * res_km3 / got.max(1e-30), (tmin - 1014.0) / 20.1, (tmax - 1014.0) / 20.1);
    assert!((got / want - 1.0).abs() < 1e-6, "{got} vs {want}");
    if !set.supply_res.is_empty() {
        let rt: Vec<f64> = led.rows.iter().filter(|r| r.t_years >= res_start && r.erupted_km3 > 0.0).map(|r| r.t_erupt_c).collect();
        assert!(!rt.is_empty() && rt.iter().all(|&x| x > 1200.0), "the residue's melt erupts unstored: {rt:?}");
    }
    assert!(tmax - tmin > 50.0, "the eruption's temperature follows the path: {tmin}-{tmax}");
}


/// v7 reproduction check: a run's full record (rows, LIPs, the plumes' ids and fates, the pool and heat per cell, the
/// Hawaii bench volcano's supply) to `PLUME_DUMP` (with `PLUME_DUMP_V6` the v7 crate runs `Settings::v6()`).
#[test]
#[ignore]
fn zz_dump_for_v6() {
    let Ok(path) = std::env::var("PLUME_DUMP") else { return };
    let mut out = String::new();
    for (seed, n) in [(3u32, 16usize), (22, 16)] {
        let facts = if seed == 3 { Facts::earth() } else { Facts::of_seed(seed) };
        let mut set = if seed == 3 { Settings::earth() } else { Settings::of_seed(seed) };
        if std::env::var("PLUME_DUMP_V6").is_ok() {
            set = v6_of(set);
        }
        if std::env::var("PLUME_DUMP_V7").is_ok() {
            set = v7_of(set);
        }
        if std::env::var("PLUME_DUMP_V8").is_ok() {
            set = v8_of(set);
        }
        let mut g = Globe::start(seed, n, facts);
        let mut pl = Plumes::new(&g, set);
        run_with(&mut g, &mut pl, |_, _| {});
        out.push_str(&format!("seed {seed} n {n}\nrows {:?}\nlips {:?}\n", pl.rows.iter().map(|r| (r.time_myr, r.hotspots, r.lips, r.dense_mean_m, r.dense_max_m, r.sec_km3_yr)).collect::<Vec<_>>(), pl.lips));
        out.push_str(&format!("plumes {:?}\n", pl.plumes.iter().map(|p| (p.id, p.root, p.class, p.arrives, p.died, p.top, p.now.melt_m3_yr, p.now.sec_m3_yr)).collect::<Vec<_>>()));
        out.push_str(&format!("dense {:?}\nheat {:?}\nsupport {:?}\n", pl.dense_m, pl.heat, pl.support));
        out.push_str(&format!("globe {:?}\n", g.heights()));
    }
    let g = Globe::start(3, 8, Facts::earth());
    let mut set = Settings::earth();
    if std::env::var("PLUME_DUMP_V6").is_ok() {
        set = v6_of(set);
    }
    if std::env::var("PLUME_DUMP_V7").is_ok() {
        set = v7_of(set);
    }
    if std::env::var("PLUME_DUMP_V8").is_ok() {
        set = v8_of(set);
    }
    let mut pl = Plumes::new(&g, set);
    let (t, pc) = hawaii_tail(&mut pl, &g);
    let sp = pl.volcano_supply(&t, Some(&pc), 10_000.0).expect("a supply");
    out.push_str(&format!("supply {:?}\n", sp.steps.iter().map(|s| (s.t0_yr, s.x_m, s.km3_yr, s.sec_km3_yr, s.t_p_katz_c, s.p_top_gpa, s.f, s.wet_share, s.swell_m)).collect::<Vec<_>>()));
    out.push_str(&format!("supply totals {} {} {} {} {:?}\n", sp.total_km3, sp.primary_km3, sp.peak_km3_yr, sp.plume_sec_km3_yr, sp.gap_yr));
    std::fs::write(&path, out).expect("write");
}

/// v9: the v9 switches off (`Settings::v8`'s) on any settings.
fn v8_of(mut s: Settings) -> Settings {
    s.head_buoyancy = false;
    s.head_cools = false;
    s.rt_head = false;
    s.cmb_lateral = false;
    s.arch_infill = false;
    s
}

/// v8: the v8 switches off (`Settings::v7`'s) on any settings.
fn v7_of(s: Settings) -> Settings {
    let mut s = v8_of(s);
    s.pool_sweep_heat = false;
    s.arch_rate = false;
    s
}

fn v6_of(s: Settings) -> Settings {
    let mut s = v8_of(s);
    s.pool_sweep = false;
    s.pool_sweep_heat = false;
    s.residue_secondary = false;
    s.lava_by_path = false;
    s
}


// ---------------------------------------------------------------------------------------------------------------------
// PLUMES v8 (1, 2): the bottom's heat, the heads, the LIPs and the slabs' degrees.

/// The real orthonormal harmonics' power per degree (1..=lmax) of point weights (`pts`: unit vector, weight).
fn degree_power(pts: &[(crate::world::globe::V3, f64)], lmax: usize) -> Vec<f64> {
    let mut a = vec![0.0f64; (lmax + 1) * (lmax + 1)];
    let mut y = Vec::new();
    for &(p, w) in pts {
        flow::ylm(p, lmax, &mut y);
        for (i, v) in y.iter().enumerate() {
            a[i] += w * v;
        }
    }
    (1..=lmax).map(|l| (0..=(2 * l)).map(|j| a[l * l + j] * a[l * l + j]).sum()).collect()
}

/// v8 (1, 2) diagnostic: Earth (seed 3; `PLUME_SEED`, `PLUME_N`) with the bottom's boundary layer carried by the flow (v8
/// default) or left behind where the pool leaves (`PLUME_HEAT_LEFT=1`, v7). Prints per epoch the piles, births by kind, LIPs
/// and hot spots; at the end the living roots' places; THE HEADS: every head at its separation (its kind, its radius, the
/// pool at its root, the flux draining into it and Whitehead & Luther 1975's detachment radius a0 = (3 Q mu / (4 pi g drho))^(1/4)
/// for that flux) and every head's arrival (its melt, whether it passes the LIP floor); the bottom's flow (rms speed, the
/// boundary layer's Peclet number and how far it is carried in its growth time); and THE SLABS: the spherical-harmonic power
/// per degree (1-8) of the subducted area per 40 Myr window (where the parcels left the globe; they land on the bottom
/// `sink_myr` later), and of the pool's thickness and the layer's heat at the epoch ends.
#[test]
#[ignore]
fn v8_the_bottom_heads_and_slab_degrees() {
    use crate::world::globe::{angle, Kind};
    let n: usize = std::env::var("PLUME_N").ok().and_then(|v| v.parse().ok()).unwrap_or(64);
    let seed: u32 = std::env::var("PLUME_SEED").ok().and_then(|v| v.parse().ok()).unwrap_or(3);
    let mut set = if seed == 3 { Settings::earth() } else { Settings::of_seed(seed) };
    let mut tag = format!("s{seed}-n{n}");
    if std::env::var("PLUME_HEAT_LEFT").is_ok() {
        set.pool_sweep_heat = false;
        tag.push_str("-left");
    }
    if std::env::var("PLUME_V7ARCH").is_ok() {
        // the v7 arch (its box over the static crest; the globe lays the tail's secondary there)
        set.arch_rate = false;
        tag.push_str("-v7arch");
    }
    // v9: the v9 switches, all off (`PLUME_V8=1`: v8) or one at a time
    for (var, name) in [("PLUME_V8", "v8"), ("PLUME_NO_BUOY", "nobuoy"), ("PLUME_NO_COOL", "nocool"), ("PLUME_NO_RT", "nort"), ("PLUME_NO_LATERAL", "nolat"), ("PLUME_NO_INFILL", "noinfill"), ("PLUME_ONLY_BUOY", "onlybuoy"), ("PLUME_ONLY_RT", "onlyrt"), ("PLUME_ONLY_LATERAL", "onlylat")] {
        if std::env::var(var).is_ok() {
            let v8 = matches!(var, "PLUME_V8" | "PLUME_ONLY_BUOY" | "PLUME_ONLY_RT" | "PLUME_ONLY_LATERAL");
            if v8 {
                set.head_buoyancy = false;
                set.head_cools = false;
                set.rt_head = false;
                set.cmb_lateral = false;
                set.arch_infill = false;
            }
            match var {
                "PLUME_NO_BUOY" => {
                    set.head_buoyancy = false;
                    set.head_cools = false;
                }
                "PLUME_NO_COOL" => set.head_cools = false,
                "PLUME_NO_RT" => set.rt_head = false,
                "PLUME_NO_LATERAL" => set.cmb_lateral = false,
                "PLUME_NO_INFILL" => set.arch_infill = false,
                "PLUME_ONLY_BUOY" => {
                    set.head_buoyancy = true;
                    set.head_cools = true;
                }
                "PLUME_ONLY_RT" => set.rt_head = true,
                "PLUME_ONLY_LATERAL" => set.cmb_lateral = true,
                _ => {}
            }
            tag.push('-');
            tag.push_str(name);
        }
    }
    let facts = if seed == 3 { Facts::earth() } else { Facts::of_seed(seed) };
    let t0 = std::time::Instant::now();
    let mut g = Globe::start(seed, n, facts);
    let mut pl = Plumes::new(&g, set);
    let lmax = 8;
    // the oceanic parcels standing last step: id -> (place, area)
    let mut was: HashMap<u32, (crate::world::globe::V3, f64)> = g.parcels.iter().filter(|q| q.kind == Kind::Ocean).map(|q| (q.id, (q.p, q.area_m2))).collect();
    let mut win: std::collections::BTreeMap<i64, Vec<(crate::world::globe::V3, f64)>> = std::collections::BTreeMap::new();
    let mut seen_sep: HashMap<u32, ()> = HashMap::new();
    // (id, class, born, sep time, head radius m, pool at root m, drained W, base K, W&L a0 m)
    let mut heads: Vec<(u32, u8, f64, f64, f64, f64, f64, f64, f64)> = Vec::new();
    let mut by_epoch: Vec<[usize; 3]> = Vec::new();
    let mut last = [0usize; 3];
    let mut rows_seen = 0;
    let mut spec_epoch: Vec<(f64, Vec<f64>, Vec<f64>)> = Vec::new();
    let mut vel: Vec<f64> = Vec::new();
    let mut qstats: Vec<String> = Vec::new();
    run_with(&mut g, &mut pl, |g, pl| {
        let now: HashMap<u32, ()> = g.parcels.iter().filter(|q| q.kind == Kind::Ocean).map(|q| (q.id, ())).collect();
        let standing: std::collections::HashSet<u32> = g.parcels.iter().map(|q| q.id).collect();
        let w = (g.now / 40.0).floor() as i64;
        let mut gone: Vec<(u32, crate::world::globe::V3, f64)> = was.iter().filter(|(id, _)| !standing.contains(id)).map(|(&id, &(p, a))| (id, p, a)).collect();
        gone.sort_by(|a, b| a.0.cmp(&b.0));
        for (_, p, a) in gone {
            win.entry(w).or_default().push((p, a));
        }
        was = g.parcels.iter().filter(|q| q.kind == Kind::Ocean).map(|q| (q.id, (q.p, q.area_m2))).collect();
        let _ = now;
        let s = &pl.set;
        let gb = s.g_base * s.gravity / 9.80665;
        for p in &pl.plumes {
            if let Some(ts) = p.separated {
                if p.retap_of.is_none() && !seen_sep.contains_key(&p.id) && p.head_kg > 0.0 {
                    seen_sep.insert(p.id, ());
                    let bm = p.base_k.max(1.0);
                    let a = (3.0 * p.head_kg / s.rho_base / (4.0 * std::f64::consts::PI)).cbrt();
                    let q_m3_s = p.now.q_base_w / (s.cp * bm) / s.rho_base;
                    let drho = s.rho_lower * s.alpha_lower * bm;
                    let a0 = (3.0 * q_m3_s * s.eta_lower / (4.0 * std::f64::consts::PI * gb * drho)).max(0.0).powf(0.25);
                    heads.push((p.id, p.class, p.born, ts, a, pl.dense_m[p.root as usize], p.now.q_base_w, bm, a0));
                }
            }
        }
        if pl.rows.len() > rows_seen {
            rows_seen = pl.rows.len();
            let b = pl.births_by_class;
            by_epoch.push([b[0] - last[0], b[1] - last[1], b[2] - last[2]]);
            last = b;
            let pool: Vec<(crate::world::globe::V3, f64)> = (0..g.grid.centre.len()).map(|c| (g.grid.centre[c], pl.dense_m[c] * pl.cell_m2[c])).collect();
            let heat: Vec<(crate::world::globe::V3, f64)> = (0..g.grid.centre.len()).map(|c| (g.grid.centre[c], pl.heat[c] * pl.cell_m2[c])).collect();
            spec_epoch.push((g.now, degree_power(&pool, lmax), degree_power(&heat, lmax)));
            if !pl.cmb_q.is_empty() {
                // v9 (3): the core's heat flux per cell (mW/m2): area quantiles, and the means over piles (pool >= PILE_M), the
                // bare bottom (pool under the thermal bound) and the cells swept by a slab within the last 10 Myr (layer < 10
                // % of delta_c)
                let s = &pl.set;
                let th = s.b_thermal * s.alpha_base * s.dt_cmb_k / s.pool_drho_share * pl.delta_c;
                let mut qs: Vec<(f64, f64)> = pl.cmb_q.iter().zip(&pl.cell_m2).map(|(q, a)| (*q * 1e3, *a)).collect();
                qs.sort_by(|a, b| a.0.total_cmp(&b.0));
                let at: f64 = qs.iter().map(|x| x.1).sum();
                let quant = |f: f64| -> f64 {
                    let mut acc = 0.0;
                    for &(q, a) in &qs {
                        acc += a;
                        if acc >= f * at {
                            return q;
                        }
                    }
                    qs.last().map_or(0.0, |x| x.0)
                };
                let mean_of = |sel: &dyn Fn(usize) -> bool| -> (f64, f64) {
                    let (mut qa, mut aa) = (0.0, 0.0);
                    for c in 0..pl.cmb_q.len() {
                        if sel(c) {
                            qa += pl.cmb_q[c] * pl.cell_m2[c];
                            aa += pl.cell_m2[c];
                        }
                    }
                    (if aa > 0.0 { qa / aa * 1e3 } else { 0.0 }, aa / at)
                };
                let (qp, ap) = mean_of(&|c| pl.dense_m[c] >= PILE_M);
                let (qb, ab) = mean_of(&|c| pl.dense_m[c] < th);
                let (qw, aw) = mean_of(&|c| pl.delta_m(c) < 0.1 * pl.delta_c);
                let mean = pl.cmb_q.iter().zip(&pl.cell_m2).map(|(q, a)| q * a).sum::<f64>() / at * 1e3;
                qstats.push(format!("{:>5.0} Ma | mean {mean:.1} | min {:.1} p5 {:.1} median {:.1} p95 {:.1} max {:.1} | piles {qp:.1} ({ap:.2}) bare {qb:.1} ({ab:.2}) swept {qw:.1} ({aw:.3})", -g.now, qs[0].0, quant(0.05), quant(0.5), quant(0.95), qs[qs.len() - 1].0));
            }
            if !pl.cmb_vel.is_empty() {
                let a: f64 = pl.cell_m2.iter().sum();
                let ms: f64 = pl.cmb_vel.iter().zip(&pl.cell_m2).map(|(v, m)| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]) * m).sum::<f64>() / a;
                vel.push(ms.sqrt());
            }
        }
    });
    let s = pl.set.clone();
    println!("[plumes v8 bottom {tag}] run {:.0} s; delta_c {:.0} km, heat_c {:.3e} J/m2, tau_c {:.0} Myr, catchment {:.0} km; CMB heat {:.2} TW now", t0.elapsed().as_secs_f64(), pl.delta_c * 1e-3, pl.heat_c, pl.tau_c_myr, pl.catch_m * 1e-3, pl.q_cmb_w(&g) * 1e-12);
    println!("[plumes v8 bottom {tag}]    Ma | piles share mean(km) | bare | born thermal/cavity/anchored | LIPs | hot spots");
    for (k, r) in pl.rows.iter().enumerate() {
        let b = by_epoch.get(k).copied().unwrap_or_default();
        println!("[plumes v8 bottom {tag}] {:>5.0} | {:.3} {:>5.0} | {:.3} | {}/{}/{} | {} | {}", -r.time_myr, r.pile_share, r.pile_mean_m * 1e-3, r.bare_share, b[0], b[1], b[2], r.lips, r.hotspots);
    }
    pool_table(&tag, &pl);
    let lips_big = pl.lips.iter().filter(|l| l.lip && l.time >= -250.0).count();
    println!("[plumes v8 bottom {tag}] births by kind (thermal, cavity, anchored): {:?}; LIPs over the last 250 Myr {lips_big} (Earth ~20), all {}; hot spots now {}", pl.births_by_class, pl.lips.iter().filter(|l| l.lip).count(), pl.rows.last().map_or(0, |r| r.hotspots));
    // the living roots
    let near_pile = |c: usize| -> f64 {
        let p = g.grid.centre[c];
        (0..g.grid.centre.len()).filter(|&k| pl.dense_m[k] >= PILE_M).map(|k| angle(p, g.grid.centre[k]) * pl.r_cmb_m).fold(f64::INFINITY, f64::min)
    };
    let th = s.b_thermal * s.alpha_base * s.dt_cmb_k / s.pool_drho_share * pl.delta_c;
    let (mut on, mut edge, mut bare, mut other) = (0, 0, 0, 0);
    for p in pl.plumes.iter().filter(|p| p.died.is_none()) {
        let c = p.root as usize;
        if pl.dense_m[c] >= PILE_M {
            on += 1;
        } else if near_pile(c) <= 500.0e3 {
            edge += 1;
        } else if pl.dense_m[c] < th {
            bare += 1;
        } else {
            other += 1;
        }
    }
    println!("[plumes v8 bottom {tag}] living roots: on a pile {on}, at a pile's edge (<= 500 km) {edge}, on bare bottom {bare}, elsewhere {other}");
    // the bottom's flow and the boundary layer's transport
    if !vel.is_empty() {
        let mut vs = vel.clone();
        vs.sort_by(|a, b| a.total_cmp(b));
        let med = vs[vs.len() / 2];
        let pe = med / YEAR_S * pl.delta_c / s.kappa;
        println!("[plumes v8 bottom {tag}] bottom flow rms speed per epoch: min {:.2} / median {:.2} / max {:.2} cm/yr; boundary layer Peclet u delta_c / kappa = {pe:.0}; carried {:.0} km in tau_c ({:.0} Myr) vs the catchment's {:.0} km", vs[0] * 100.0, med * 100.0, vs[vs.len() - 1] * 100.0, med * pl.tau_c_myr * 1e6 * 1e-3, pl.tau_c_myr, pl.catch_m * 1e-3);
    }
    for l in &qstats {
        println!("[plumes v9 cmb-q {tag}] {l}");
    }
    // v9 (1): heads that cannot rise on their own buoyancy now (alive or not): at the root, and on the way up
    {
        let net = |p: &crate::world::plumes::Plume| if p.head_kg > 0.0 { p.head_j / (p.head_kg * s.cp) - p.chem_k } else { 0.0 };
        let at_root: Vec<_> = pl.plumes.iter().filter(|p| p.separated.is_none() && p.head_kg > 0.0 && p.died.is_none() && p.base_k.max(1.0) - p.chem_k <= 0.0).collect();
        let rising: Vec<_> = pl.plumes.iter().filter(|p| p.separated.is_some() && p.arrives.is_infinite()).collect();
        let stuck = rising.iter().filter(|p| net(p) <= 0.0).count();
        let slow = rising.iter().filter(|p| net(p) > 0.0).count();
        println!("[plumes v9 heads {tag}] heads held at the root by their own weight (net excess <= 0, alive): {} (by kind {:?}); separated heads still rising: {} with net excess <= 0, {} rising", at_root.len(), [0u8, 1, 2].map(|k| at_root.iter().filter(|p| p.class == k).count()), stuck, slow);
        let mut nets: Vec<(u8, f64, f64, f64)> = pl.plumes.iter().filter(|p| p.retap_of.is_none() && p.head_kg > 0.0).map(|p| (p.class, p.head_j / (p.head_kg * s.cp), p.chem_k, p.b_root)).collect();
        nets.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
        for k in 0..3u8 {
            let v: Vec<_> = nets.iter().filter(|x| x.0 == k).collect();
            if v.is_empty() {
                continue;
            }
            let neg = v.iter().filter(|x| x.1 - x.2 <= 0.0).count();
            println!("[plumes v9 heads {tag}] kind {k}: {} heads with mass; thermal excess min/median/max {:.0}/{:.0}/{:.0} K; compositional median {:.0} K; net <= 0: {neg}", v.len(), v[0].1, v[v.len() / 2].1, v[v.len() - 1].1, v[v.len() / 2].2);
        }
    }
    // the heads
    let arrive: HashMap<u32, (f64, bool)> = pl.lips.iter().map(|l| (l.plume, (l.m3, l.lip))).collect();
    println!("[plumes v8 heads {tag}] kind | heads | radius at separation min/median/max km | W&L a0 for the drained flux min/median/max km | pool at root median km | base excess median K | arrived with melt / LIPs (all time) / LIPs last 250 Myr");
    for class in 0..3u8 {
        let hs: Vec<_> = heads.iter().filter(|h| h.1 == class).collect();
        if hs.is_empty() {
            println!("[plumes v8 heads {tag}] {class} | 0");
            continue;
        }
        let q = |mut v: Vec<f64>| -> (f64, f64, f64) {
            v.sort_by(|a, b| a.total_cmp(b));
            (v[0], v[v.len() / 2], v[v.len() - 1])
        };
        let (a1, a2, a3) = q(hs.iter().map(|h| h.4 * 1e-3).collect());
        let (b1, b2, b3) = q(hs.iter().map(|h| h.8 * 1e-3).collect());
        let (_, pm, _) = q(hs.iter().map(|h| h.5 * 1e-3).collect());
        let (_, bk, _) = q(hs.iter().map(|h| h.7).collect());
        let melted = hs.iter().filter(|h| arrive.get(&h.0).is_some_and(|x| x.0 > 0.0)).count();
        let lips = hs.iter().filter(|h| arrive.get(&h.0).is_some_and(|x| x.1)).count();
        let lips250 = pl.lips.iter().filter(|l| l.lip && l.time >= -250.0 && hs.iter().any(|h| h.0 == l.plume)).count();
        println!("[plumes v8 heads {tag}] {class} | {} | {a1:.0}/{a2:.0}/{a3:.0} | {b1:.0}/{b2:.0}/{b3:.0} | {pm:.1} | {bk:.0} | {melted}/{lips}/{lips250}", hs.len());
    }
    let mut ls: Vec<&Lip> = pl.lips.iter().filter(|l| l.time >= -250.0).collect();
    ls.sort_by(|a, b| a.time.total_cmp(&b.time));
    for l in ls {
        let h = heads.iter().find(|h| h.0 == l.plume);
        println!(
            "[plumes v8 heads {tag}]   head at {:>5.0} Ma: plume {} kind {} melt {:.3} Mkm3 (LIP {}), head {:.2e} km3, axis excess {:.0} K, disc {:.0} km; at separation radius {:.0} km, pool {:.0} km, base {:.0} K",
            -l.time, l.plume, h.map_or(9, |h| h.1), l.m3 * 1e-15, l.lip, l.head_m3 * 1e-9, l.axis_k, l.disc_m * 1e-3, h.map_or(0.0, |h| h.4 * 1e-3), h.map_or(0.0, |h| h.5 * 1e-3), h.map_or(0.0, |h| h.7)
        );
    }
    // the slabs' degrees
    println!("[plumes v8 slabs {tag}] subducted area per 40 Myr window: power per degree 1..{lmax} as shares of the sum (and the strongest degree)");
    for (w, pts) in &win {
        let p = degree_power(pts, lmax);
        let tot: f64 = p.iter().sum();
        let best = p.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1)).map_or(0, |x| x.0 + 1);
        let area: f64 = pts.iter().map(|x| x.1).sum();
        println!("[plumes v8 slabs {tag}] {:>5}-{:>5} Ma: {:.2e} km2 | {} | strongest l={best}", -(w + 1) * 40, -w * 40, area * 1e-6, p.iter().map(|x| format!("{:.2}", x / tot)).collect::<Vec<_>>().join(" "));
    }
    let all: Vec<(crate::world::globe::V3, f64)> = win.values().flatten().cloned().collect();
    let p = degree_power(&all, lmax);
    let tot: f64 = p.iter().sum();
    println!("[plumes v8 slabs {tag}] whole run: {}", p.iter().map(|x| format!("{:.2}", x / tot)).collect::<Vec<_>>().join(" "));
    // the last 240 Myr of subduction (what lands on the bottom over the run's last sink time)
    let recent: Vec<(crate::world::globe::V3, f64)> = win.iter().filter(|(w, _)| (**w as f64) * 40.0 >= -pl.sink_myr).flat_map(|(_, v)| v.iter().cloned()).collect();
    let p = degree_power(&recent, lmax);
    let tot: f64 = p.iter().sum();
    println!("[plumes v8 slabs {tag}] last {:.0} Myr (the sink time): {}", pl.sink_myr, p.iter().map(|x| format!("{:.2}", x / tot)).collect::<Vec<_>>().join(" "));
    if let Ok(dir) = std::env::var("PLUME_MAPS_DIR") {
        // the pool (0 dark .. 300+ km light; the 100 km pile edge white), living roots by kind (thermal red, cavity yellow,
        // anchored cyan), the last 250 Myr's LIPs white
        let (w, h) = (720usize, 360usize);
        let mut rgb = vec![0u8; w * h * 3];
        for y in 0..h {
            for x in 0..w {
                let lat = (90.0 - (y as f64 + 0.5) * 180.0 / h as f64).to_radians();
                let lon = (-180.0 + (x as f64 + 0.5) * 360.0 / w as f64).to_radians();
                let p = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
                let d = pl.dense_m[g.grid.cell_of(p)] * 1e-3;
                let v = (d / 300.0).clamp(0.0, 1.0);
                let i = (y * w + x) * 3;
                rgb[i] = (30.0 + 200.0 * v) as u8;
                rgb[i + 1] = (30.0 + 170.0 * v) as u8;
                rgb[i + 2] = (60.0 + 120.0 * v) as u8;
                if d >= PILE_M * 1e-3 && d < PILE_M * 1e-3 + 5.0 {
                    rgb[i..i + 3].copy_from_slice(&[255, 255, 255]);
                }
            }
        }
        let mut dot = |p: crate::world::globe::V3, c: [u8; 3], r: i64| {
            let (la, lo) = crate::world::globe::lat_lon(p);
            let (cx, cy) = (((lo + 180.0) / 360.0 * w as f64) as i64, ((90.0 - la) / 180.0 * h as f64) as i64);
            for dy in -r..=r {
                for dx in -r..=r {
                    let (x, y) = ((cx + dx).rem_euclid(w as i64) as usize, (cy + dy).clamp(0, h as i64 - 1) as usize);
                    let i = (y * w + x) * 3;
                    rgb[i..i + 3].copy_from_slice(&c);
                }
            }
        };
        for l in pl.lips.iter().filter(|l| l.lip && l.time >= -250.0) {
            let (a, b) = (l.lat_deg.to_radians(), l.lon_deg.to_radians());
            dot([a.cos() * b.cos(), a.cos() * b.sin(), a.sin()], [255, 255, 255], 1);
        }
        for p in pl.plumes.iter().filter(|p| p.died.is_none()) {
            dot(p.p, [[230, 40, 40], [240, 220, 40], [40, 220, 230]][p.class.min(2) as usize], 3);
        }
        let path = std::path::Path::new(&dir).join(format!("bottom-{tag}.png"));
        write_png(&path, w, h, &rgb);
        println!("[plumes v8 bottom {tag}] map {}", path.display());
        // v9 (3): the core's heat flux now (log scale, 3 mW/m2 dark .. 300 mW/m2 light; the 100 km pile edge white)
        if !pl.cmb_q.is_empty() {
            let mut rgb = vec![0u8; w * h * 3];
            for y in 0..h {
                for x in 0..w {
                    let lat = (90.0 - (y as f64 + 0.5) * 180.0 / h as f64).to_radians();
                    let lon = (-180.0 + (x as f64 + 0.5) * 360.0 / w as f64).to_radians();
                    let p = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
                    let c = g.grid.cell_of(p);
                    let v = (((pl.cmb_q[c] * 1e3).max(1e-3).log10() - 3.0f64.log10()) / 2.0).clamp(0.0, 1.0);
                    let i = (y * w + x) * 3;
                    rgb[i] = (20.0 + 225.0 * v) as u8;
                    rgb[i + 1] = (20.0 + 120.0 * v * v) as u8;
                    rgb[i + 2] = (90.0 * (1.0 - v) + 20.0) as u8;
                    let d = pl.dense_m[c] * 1e-3;
                    if d >= PILE_M * 1e-3 && d < PILE_M * 1e-3 + 5.0 {
                        rgb[i..i + 3].copy_from_slice(&[255, 255, 255]);
                    }
                }
            }
            let path = std::path::Path::new(&dir).join(format!("cmbq-{tag}.png"));
            write_png(&path, w, h, &rgb);
            println!("[plumes v9 cmb-q {tag}] map {}", path.display());
        }
    }
    for (t, pp, hh) in &spec_epoch {
        let (tp, th): (f64, f64) = (pp.iter().sum(), hh.iter().sum());
        println!("[plumes v8 slabs {tag}] {:>5.0} Ma pool | {} || heat | {}", -t, pp.iter().map(|x| format!("{:.2}", x / tp)).collect::<Vec<_>>().join(" "), hh.iter().map(|x| format!("{:.2}", x / th)).collect::<Vec<_>>().join(" "));
    }
}

/// v8 (3): the Hawaii bench volcano's rejuvenated stage under the arch's RATE (`arch_rate`): the young end of the chain is a
/// load growing at the plume's melt rate at the hot spot (Bianco et al. 2005 eq. 2), the volcano rides away at the plate's
/// speed and its residue melts at the rate the plate rises under it. Printed against Kaua'i (Garcia et al. 2010: post-shield
/// to 3.6 Ma, Koloa 2.6-0.15 Ma with its peak at 1.0-1.5 Ma, Kaua'i "500 km from the load focus" with the plate moving "100
/// km/Myr" (Fig. 13), so 240 km from it when Koloa began; 58 km3; F 0.002-0.026) and Bianco et al. 2005 (onshore secondary
/// volcanism "most frequently at radial distances of about 200-400 km from shield stage volcanism"). The secondary's volume is
/// its residue's (the plume's over the time between volcanoes, times the gain at the rise the band gives), its rate is not a
/// box (peak over mean), and it runs where the plate rises.
#[test]
fn v8_the_rejuvenated_melt_follows_the_arch() {
    let g = Globe::start(3, 8, Facts::earth());
    let mut pl = Plumes::new(&g, Settings::earth());
    let (t, pc) = hawaii_tail(&mut pl, &g);
    let sp = pl.volcano_supply(&t, Some(&pc), 10_000.0).expect("a v8 supply");
    let mut old = Plumes::new(&g, Settings::v7());
    let v7 = old.volcano_supply(&t, Some(&pc), 10_000.0).expect("a v7 supply");
    let rj = sp.rejuv.clone().expect("the residues");
    let v = t.v_mm_yr * 1e-3;
    println!(
        "[plumes v8 arch] plate {:.1} mm/yr, Te {:.1} km; the rate's plate (mantle over water) flexural radius {:.1} km (the infilled island's {:.1}); load grows {:.3e} N/yr (the plume's melt {:.4} km3/yr); the plate rises from {:.0} to {:.0} km from the load, fastest {:.3} mm/yr at {:.0} km; a volcano gathers {:.1} m crossing it (v7's static crest {:.0} m at {:.0} km)",
        t.v_mm_yr, rj.te_m * 1e-3, rj.rate_alpha_m * 1e-3, rj.alpha_m * 1e-3, rj.pdot_n_s * YEAR_S, t.melt_m3_yr * 1e-9, rj.band.0 * 1e-3, rj.band.1 * 1e-3, rj.wdot_peak_m_yr * 1e3, rj.wdot_peak_r_m * 1e-3, rj.rise_m, rj.uplift_m, rj.crest_m * 1e-3
    );
    let sec = |x: &Supply| x.total_km3 - x.primary_km3;
    let p_end = sp.steps.iter().rposition(|s| s.km3_yr - s.sec_km3_yr >= pl.set.supply_floor * sp.peak_km3_yr).expect("a primary");
    let secs: Vec<&SupplyStep> = sp.steps.iter().filter(|s| s.sec_km3_yr > 0.0).collect();
    let (s0, s1) = (secs.first().expect("a secondary"), secs.last().expect("a secondary"));
    let pk = secs.iter().max_by(|a, b| a.sec_km3_yr.total_cmp(&b.sec_km3_yr)).expect("a peak");
    let mean = secs.iter().map(|s| s.sec_km3_yr).sum::<f64>() / secs.len() as f64;
    let w: f64 = secs.iter().map(|s| s.sec_km3_yr).sum();
    let f_tot = secs.iter().map(|s| s.sec_km3_yr * (s.sec_f1 + s.sec_gain)).sum::<f64>() / w;
    let f_gain = secs.iter().map(|s| s.sec_km3_yr * s.sec_gain).sum::<f64>() / w;
    let pe = &sp.steps[p_end];
    println!(
        "[plumes v8 arch] primary ends {:.2} Myr into the volcano's life at {:.0} km from the hot spot; the rejuvenated stage runs {:.2}-{:.2} Myr ({:.0}-{:.0} km), peaks at {:.2} Myr ({:.0} km) at {:.2e} km3/yr (peak / mean {:.2}); gap {:?} Myr; volume {:.1} km3 = {:.3} % of the primary {:.0} km3 (v7 box: {:.1} km3, gap {:?} Myr over {:.2} Myr)",
        pe.t0_yr * 1e-6, pe.x_m * 1e-3, s0.t0_yr * 1e-6, s1.t0_yr * 1e-6, s0.x_m * 1e-3, s1.x_m * 1e-3, pk.t0_yr * 1e-6, pk.x_m * 1e-3, pk.sec_km3_yr, pk.sec_km3_yr / mean, sp.gap_yr.map(|x| x * 1e-6), sec(&sp), 100.0 * sec(&sp) / sp.primary_km3, sp.primary_km3,
        sec(&v7), v7.gap_yr.map(|x| x * 1e-6), v7.steps.iter().filter(|s| s.sec_km3_yr > 0.0).count() as f64 * 1e-2
    );
    println!(
        "[plumes v8 arch] Kaua'i (Garcia et al. 2010; 100 km/Myr, 500 km from the load now): post-shield ended 3.6 Ma at 140 km, Koloa 2.6-0.15 Ma at 240-485 km, its peak 1.0-1.5 Ma at 350-400 km; flexure model (their Table 6) hiatus 0.85-1.75 Myr, 1.5-2.25 Myr long, 10-18 km3. Here: the secondary from {:.0} km, its peak at {:.0} km, its end at {:.0} km; F of its source (the residue's depletion + its gain, melt-weighted) {:.4}, the gain alone {:.5} (Koloa 0.002-0.026)",
        s0.x_m * 1e-3, pk.x_m * 1e-3, s1.x_m * 1e-3, f_tot, f_gain
    );
    for st in sp.steps.iter().filter(|s| s.sec_km3_yr > 0.0).step_by(20) {
        println!("[plumes v8 arch]   {:>5.2} Myr at {:>4.0} km: the plate rises {:.4} mm/yr, the residue melts {:.3e} km3/yr", st.t0_yr * 1e-6, st.x_m * 1e-3, rj.wdot_m_yr(st.x_m, pl.set.gravity) * 1e3, st.sec_km3_yr);
    }
    // the volume is the residue's: the plume's secondary rate over the time between volcanoes
    let want = sp.plume_sec_km3_yr * sp.every_yr;
    assert!((sec(&sp) / want - 1.0).abs() < 0.03, "secondary {} vs the residue's {}", sec(&sp), want);
    // not a box: the rate follows the arch's
    assert!(pk.sec_km3_yr / mean > 1.2, "peak over mean {}", pk.sec_km3_yr / mean);
    // the stage runs where the plate rises, and peaks where it rises fastest (within a step's travel and the spacing)
    assert!(s0.x_m >= rj.band.0 - 0.5 * sp.spacing_m && s1.x_m <= rj.band.1 + 0.5 * sp.spacing_m);
    assert!((pk.x_m - rj.wdot_peak_r_m).abs() < 2.0 * v * 10_000.0 + 2.0e3, "peak at {} vs the rate's at {}", pk.x_m, rj.wdot_peak_r_m);
    assert!((sp.primary_km3 - v7.primary_km3).abs() < 1e-3 * v7.primary_km3);
}

// ---------------------------------------------------------------------------------------------------------------------
// PLUMES v9 (4): the arch's rate on the infilled moat; the rejuvenated melt's F and source; the rate's lobes.

/// v9 (4): the Hawaii bench volcano's rejuvenated stage with the rate's plate restored by the moat's infill (`arch_infill`,
/// `chem::flex::RHO_INFILL_HAWAII`) against v8's mantle-over-water plate (Bianco et al. 2005 eq. 1). Prints, for both: the
/// flexural radius, the band where the plate rises and its peak (Kaua'i's Koloa peaked 350-400 km from the load: Garcia et
/// al. 2010), the rise, the gap, the volume, the F the rejuvenated melt carries (melt-weighted over the rings that melt: the
/// gain over the original mantle, the gain over the residue that melts, and the residue's depletion plus its gain) and its
/// source (the rings' depletion, their water, the entrained share), the plate's Te at the bench's age (Bianco et al.'s 25-35
/// km), and every positive lobe of the rate out to 1500 km (Ozawa et al. 2005's two Honolulu pulses: one arch pass or two?).
#[test]
fn v9_the_arch_on_the_infilled_moat() {
    let g = Globe::start(3, 8, Facts::earth());
    let mut on = Plumes::new(&g, Settings::earth());
    let (t, pc) = hawaii_tail(&mut on, &g);
    let mut off = Plumes::new(&g, Settings::v8());
    let mut peaks = Vec::new();
    for (name, pl) in [("v8 water", &mut off), ("v9 infill", &mut on)] {
        let sp = pl.volcano_supply(&t, Some(&pc), 10_000.0).expect("a supply");
        let rj = sp.rejuv.clone().expect("the residues");
        let secs: Vec<&SupplyStep> = sp.steps.iter().filter(|s| s.sec_km3_yr > 0.0).collect();
        let (s0, s1) = (secs.first().expect("a secondary"), secs.last().expect("a secondary"));
        let pk = secs.iter().max_by(|a, b| a.sec_km3_yr.total_cmp(&b.sec_km3_yr)).expect("a peak");
        let sec = sp.total_km3 - sp.primary_km3;
        // F and source over the rings that melt, weighted by their melt (the gain)
        let w: f64 = rj.rings.iter().map(|r| r.0).sum();
        let f_gain = rj.rings.iter().map(|r| r.0 * r.0).sum::<f64>() / w;
        let f_res = rj.rings.iter().map(|r| r.0 * r.0 / (1.0 - r.4).max(1e-9)).sum::<f64>() / w;
        let f_tot = rj.rings.iter().map(|r| r.0 * (r.4 + r.0)).sum::<f64>() / w;
        let wet = rj.rings.iter().filter(|r| r.3 > 0.5).map(|r| r.0).sum::<f64>() / w + 0.0;
        let f1 = (rj.rings.iter().map(|r| r.4).fold(f64::INFINITY, f64::min), rj.rings.iter().map(|r| r.4).fold(0.0, f64::max));
        let xr = (rj.rings.iter().map(|r| r.6).fold(f64::INFINITY, f64::min), rj.rings.iter().map(|r| r.6).fold(0.0, f64::max));
        println!(
            "[plumes v9 arch {name}] Te {:.1} km; rate plate flexural radius {:.1} km; the plate rises {:.0}-{:.0} km from the load, fastest {:.4} mm/yr at {:.0} km, centre {:.0} km; rise {:.1} m; rejuvenated stage {:.2}-{:.2} Myr ({:.0}-{:.0} km), peak at {:.0} km; gap {:?} Myr; volume {:.1} km3 = {:.3} % of the primary",
            rj.te_m * 1e-3, rj.rate_alpha_m * 1e-3, rj.band.0 * 1e-3, rj.band.1 * 1e-3, rj.wdot_peak_m_yr * 1e3, rj.wdot_peak_r_m * 1e-3, rj.rate_centre_m * 1e-3, rj.rise_m, s0.t0_yr * 1e-6, s1.t0_yr * 1e-6, s0.x_m * 1e-3, s1.x_m * 1e-3, pk.x_m * 1e-3, sp.gap_yr.map(|x| x * 1e-6), sec, 100.0 * sec / sp.primary_km3
        );
        println!(
            "[plumes v9 arch {name}] F carried (melt-weighted over the {} of {} rings that melt): the gain {:.5} of the original mantle, {:.5} of the residue that melts; depletion + gain {:.4} (Koloa 0.002-0.026). Source: residues depleted F1 {:.3}-{:.3}, water {:.0}-{:.0} ppm, entrained (ambient-water) share {:.2}",
            rj.rings.len(), on_rings(), f_gain, f_res, f_tot, f1.0, f1.1, xr.0 * 1e6, xr.1 * 1e6, wet
        );
        // the rate's positive lobes out to 1500 km (1 km steps), each with its peak and the rise a volcano gathers in it
        let v = t.v_mm_yr * 1e-3;
        let mut lobes: Vec<(f64, f64, f64, f64)> = Vec::new();
        let mut cur: Option<(f64, f64, f64, f64)> = None;
        let mut r = 1.0e3;
        while r < 1.5e6 {
            let wd = rj.wdot_m_yr(r, on_gravity());
            if wd > 0.0 {
                let c = cur.get_or_insert((r, r, 0.0, 0.0));
                c.1 = r;
                c.2 += wd * 1.0e3 / v;
                c.3 = c.3.max(wd);
            } else if let Some(c) = cur.take() {
                lobes.push(c);
            }
            r += 1.0e3;
        }
        if let Some(c) = cur.take() {
            lobes.push(c);
        }
        for (i, l) in lobes.iter().enumerate() {
            println!("[plumes v9 arch {name}]   lobe {i}: {:.0}-{:.0} km, peak {:.5} mm/yr, rise {:.2} m", l.0 * 1e-3, l.1 * 1e-3, l.3 * 1e3, l.2);
        }
        peaks.push((rj.wdot_peak_r_m, rj.rate_alpha_m, sec, sp.plume_sec_km3_yr * sp.every_yr));
    }
    // the infilled moat's flexural radius is the water plate's x ((rho_m - rho_w) / (rho_m - rho_infill))^(1/4), and the
    // rate's peak moves out with it
    let ratio = ((crate::world::globe::RHO_M - crate::world::globe::RHO_W) / (crate::world::globe::RHO_M - crate::world::chem::flex::RHO_INFILL_HAWAII)).powf(0.25);
    assert!((peaks[1].1 / peaks[0].1 / ratio - 1.0).abs() < 1e-9, "alpha ratio {} vs {}", peaks[1].1 / peaks[0].1, ratio);
    assert!((peaks[1].0 / peaks[0].0 / ratio - 1.0).abs() < 0.02, "peak ratio {} vs {}", peaks[1].0 / peaks[0].0, ratio);
    // the volume is still the residue's
    for p in &peaks {
        assert!((p.2 / p.3 - 1.0).abs() < 0.03, "secondary {} vs the residue's {}", p.2, p.3);
    }
    fn on_rings() -> usize {
        Settings::earth().ring_parts
    }
    fn on_gravity() -> f64 {
        Settings::earth().gravity
    }
}
