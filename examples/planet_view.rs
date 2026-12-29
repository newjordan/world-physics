//! Inspect the globe around a realm, take a section or trace its drift.
//!
//! usage:
//!   planet_view globe <seed> <n> <px> <out.png>
//!       the planet from far off over the realm (orthographic): sea by depth, land by height, lit from the north-west;
//!       the realm's map outlined.
//!   planet_view slice <seed> <n> <km across> <km down> <m per px> <along km> <out.png>
//!       a vertical section through the planet along the realm's west-east line, `along km` east of its middle: every
//!       pixel is the voxel at that point (`Planet::mat_at`, voxels the pixel's size), from 2 km over the sea down.
//!   planet_view track <seed> <n>
//!       prints the realm's place through the globe's history and the globe's rows.

use world_physics::world::geology::Rock;
use world_physics::world::globe::{self, V3, dot, norm};
use world_physics::world::voxel::{self, AIR, CORE, FRESH, MANTLE, SEA, mat_rock};
use world_physics::world::voxel_planet::{self, Planet, Spec, Where};

type Rgb = [f32; 3];

fn rock_rgb(r: Rock) -> Rgb {
    let c: [u8; 3] = match r {
        Rock::Gneiss => [128, 112, 118],
        Rock::Schist => [104, 110, 92],
        Rock::Seafloor => [58, 62, 70],
        Rock::Granite => [186, 160, 150],
        Rock::Basalt => [64, 60, 66],
        Rock::Tuff => [176, 158, 140],
        Rock::Sandstone => [196, 160, 112],
        Rock::Shale => [112, 110, 112],
        Rock::Limestone => [196, 192, 176],
        Rock::Chalk => [226, 222, 208],
        Rock::Peat => [84, 66, 46],
        Rock::Coal => [36, 34, 34],
        Rock::Salt => [222, 208, 200],
        Rock::Ironstone => [140, 76, 54],
        Rock::Slate => [80, 88, 100],
        Rock::Marble => [214, 214, 220],
        Rock::Quartzite => [206, 196, 170],
        Rock::Breccia => [150, 110, 76],
    };
    [f32::from(c[0]), f32::from(c[1]), f32::from(c[2])]
}

fn mat_rgb(m: u8) -> Rgb {
    match m {
        AIR => [214.0, 222.0, 230.0],
        SEA => [40.0, 78.0, 120.0],
        FRESH => [70.0, 120.0, 160.0],
        MANTLE => [96.0, 74.0, 58.0],
        CORE => [150.0, 120.0, 70.0],
        _ => mat_rock(m).map(rock_rgb).unwrap_or([255.0, 0.0, 255.0]),
    }
}

fn save(w: u32, h: u32, px: &[Rgb], out: &str) -> Result<(), Box<dyn std::error::Error>> {
    let rgb: Vec<u8> = px.iter().flat_map(|c| c.map(|x| x.clamp(0., 255.) as u8)).collect();
    let file = std::fs::File::create(out)?;
    let mut png = png::Encoder::new(std::io::BufWriter::new(file), w, h);
    png.set_color(png::ColorType::Rgb);
    let mut writer = png.write_header()?;
    writer.write_image_data(&rgb)?;
    writer.finish()?;
    Ok(())
}

fn height_rgb(h: f64) -> Rgb {
    if h < 0.0 {
        let t = (-h / 6000.0).clamp(0.0, 1.0) as f32;
        [70.0 - 45.0 * t, 120.0 - 70.0 * t, 160.0 - 60.0 * t]
    } else {
        let t = (h / 4000.0).clamp(0.0, 1.0) as f32;
        [120.0 + 90.0 * t, 130.0 + 50.0 * t, 90.0 + 70.0 * t]
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<String> = std::env::args().collect();
    let mode = a.get(1).map(String::as_str).unwrap_or("");
    if !matches!((mode, a.len()), ("globe", 6) | ("slice", 9) | ("track", 4)) {
        return Err("use globe SEED N PX PNG, slice SEED N ACROSS_KM DOWN_KM METRES_PER_PIXEL OFFSET_KM PNG, or track SEED N".into());
    }
    let seed: u32 = a[2].parse()?;
    let n: usize = a[3].parse()?;
    if n == 0 {
        return Err("grid resolution must be positive".into());
    }
    let dimensions = match mode {
        "globe" => {
            let px = a[4].parse::<u32>()?;
            (px, px)
        }
        "slice" => {
            let width = a[4].parse::<f64>()?;
            let depth = a[5].parse::<f64>()?;
            let scale = a[6].parse::<f64>()?;
            let offset = a[7].parse::<f64>()?;
            if !offset.is_finite() || scale <= 0. {
                return Err("invalid scale or offset".into());
            }
            ((width * 1000. / scale) as u32, (depth * 1000. / scale) as u32)
        }
        _ => (1, 1),
    };
    if dimensions.0.checked_mul(dimensions.1).is_none_or(|a| a == 0) {
        return Err("invalid image dimensions".into());
    }
    let t0 = std::time::Instant::now();
    let p = Planet::of_seed(seed, n, Spec::default());
    eprintln!(
        "[planet_view] planet of seed {seed} at n = {n} in {:.1} s; radius {:.0} km, core {:.0} km, realm at {:?}",
        t0.elapsed().as_secs_f64(),
        p.radius_m * 1e-3,
        p.core_m * 1e-3,
        globe::lat_lon(p.realm_at)
    );
    match mode {
        "globe" => {
            let px = dimensions.0;
            let out = &a[5];
            // view from over the realm: screen x = east, screen y = north
            let (c, e, nn) = (p.realm_at, p.east, p.north);
            let mut img = vec![[8.0f32, 10.0, 14.0]; (px * px) as usize];
            let light = norm([-1.0, 1.0, 1.2]);
            for j in 0..px {
                for i in 0..px {
                    let sx = (f64::from(i) + 0.5) / f64::from(px) * 2.0 - 1.0;
                    let sy = 1.0 - (f64::from(j) + 0.5) / f64::from(px) * 2.0;
                    let r2 = sx * sx + sy * sy;
                    if r2 >= 1.0 {
                        continue;
                    }
                    let sz = (1.0 - r2).sqrt();
                    let d: V3 = norm([
                        sx * e[0] + sy * nn[0] + sz * c[0],
                        sx * e[1] + sy * nn[1] + sz * c[1],
                        sx * e[2] + sy * nn[2] + sz * c[2],
                    ]);
                    let h = p.ground_m(d);
                    // shade by the ground's slope: heights a pixel east and north
                    let step = 2.0 / f64::from(px);
                    let de = norm([d[0] + step * e[0], d[1] + step * e[1], d[2] + step * e[2]]);
                    let dn = norm([d[0] + step * nn[0], d[1] + step * nn[1], d[2] + step * nn[2]]);
                    let (he, hn) = (p.ground_m(de).max(0.0), p.ground_m(dn).max(0.0));
                    let dist = step * p.radius_m;
                    let normal = norm([-(he - h.max(0.0)) / dist * 25.0, -(hn - h.max(0.0)) / dist * 25.0, 1.0]);
                    let lit = (0.55 + 0.45 * dot(normal, light) as f32).clamp(0.2, 1.2);
                    let limb = (0.35 + 0.65 * sz as f32).min(1.0);
                    let mut col = height_rgb(h);
                    if matches!(p.where_is(d), Where::Realm(..)) {
                        col = [col[0] * 1.15 + 20.0, col[1] * 1.1, col[2] * 0.9];
                    }
                    img[(j * px + i) as usize] = [col[0] * lit * limb, col[1] * lit * limb, col[2] * lit * limb];
                }
            }
            save(px, px, &img, out)?;
        }
        "slice" => {
            let m_px: f64 = a[6].parse()?;
            let along_km: f64 = a[7].parse()?;
            let out = &a[8];
            let (w, h) = dimensions;
            let (mw, mh) = Planet::map_m();
            let mut img = vec![[0.0f32; 3]; (w * h) as usize];
            for i in 0..w {
                // the pixel column's direction: along the realm's west-east line through its middle row, shifted
                let mx = 0.5 * mw + along_km * 1000.0 + (f64::from(i) + 0.5 - 0.5 * f64::from(w)) * m_px;
                let d = p.dir_of_map(mx, 0.5 * mh);
                for j in 0..h {
                    let z = 2000.0 - (f64::from(j) + 0.5) * m_px;
                    let q = [
                        d[0] * (p.radius_m + z),
                        d[1] * (p.radius_m + z),
                        d[2] * (p.radius_m + z),
                    ];
                    img[(j * w + i) as usize] = mat_rgb(p.mat_at(q));
                }
            }
            save(w, h, &img, out)?;
            eprintln!("[planet_view] slice {w} x {h} px at {m_px} m a pixel");
        }
        "track" => {
            for (t, ll) in voxel_planet::realm_track(&p) {
                println!("[track] {t:>7.1} Myr: {ll:?}");
            }
            for r in &p.globe.rows {
                println!("[row] {r:?}");
            }
            let solid = (0..4000).filter(|&k| {
                let z = 1.0 - 2.0 * (k as f64 + 0.5) / 4000.0;
                let t = k as f64 * 2.399_963_229_728_653;
                let r = (1.0 - z * z).sqrt();
                p.ground_m([r * t.cos(), r * t.sin(), z]) >= 0.0
            });
            println!("[land] {} of 4000 directions are land", solid.count());
            let _ = voxel::CHUNK;
        }
        _ => unreachable!(),
    }
    Ok(())
}
