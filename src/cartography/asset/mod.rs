//! Export one bounded volume. The raw grid always contains simulator IDs.
//! Rendering can tint exposed ground without changing the gameplay data.
pub(crate) mod agent;
mod context;
mod mesh;
pub(crate) mod planet;
mod preview;
pub(super) mod sites;
mod surface;
mod vox;
mod water;

use serde_json::json;
use std::{fs, path::Path, sync::Arc};
use world_physics::{
    MAP_H, MAP_W, hash,
    world::{
        ecology::COVERS,
        settings::Settings,
        voxel::{self, AIR, FRESH, REGOLITH, SAND, SEA, Spec, Voxels},
    },
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
const COVER: u8 = 64;

struct Tile {
    n: usize,
    step: i32,
    // Metres east, south and above sea level at the lower north-west corner.
    origin: [i32; 3],
    blocks: Vec<u8>,
    paint: Vec<u8>,
}

fn water(m: u8) -> bool {
    matches!(m, SEA | FRESH | 40..=55)
}

fn swatch(m: u8) -> (String, [u8; 3]) {
    // Four brightness variants per cover, in the order of ecology::COVERS.
    const INK: [[u8; 3]; 20] = [
        [27, 81, 120],
        [45, 139, 161],
        [67, 184, 162],
        [69, 153, 167],
        [237, 207, 177],
        [219, 240, 248],
        [149, 137, 117],
        [98, 115, 68],
        [129, 158, 79],
        [170, 161, 97],
        [43, 106, 84],
        [175, 192, 88],
        [229, 175, 94],
        [166, 164, 86],
        [108, 158, 76],
        [62, 137, 77],
        [28, 115, 85],
        [214, 173, 68],
        [136, 139, 58],
        [21, 102, 75],
    ];
    // Separate display ranges keep lake and ocean colours editable.
    const DEPTH: [[u8; 3]; 8] = [
        [130, 218, 195],
        [85, 201, 188],
        [57, 184, 186],
        [36, 163, 182],
        [27, 141, 174],
        [26, 119, 160],
        [27, 96, 146],
        [31, 77, 128],
    ];
    if (40..=55).contains(&m) {
        let i = (m - 40) % 8;
        let [r, g, b] = DEPTH[i as usize];
        return if m < 48 {
            (format!("sea {}", i + 1), [r, g, b])
        } else {
            (format!("fresh water {}", i + 1), [r, g + 10, b - 12])
        };
    }
    if let Some(rock) = voxel::mat_rock(m) {
        return (rock.name().into(), super::atlas::rock_ink(rock));
    }
    if m >= COVER && usize::from(m - COVER) < COVERS.len() * 4 {
        let i = usize::from((m - COVER) / 4);
        let tone = usize::from(m % 4);
        let rgb = INK[i].map(|c| ((u32::from(c) * [86, 96, 104, 114][tone] / 100).min(255)) as u8);
        return (format!("{} {}", COVERS[i].name(), tone + 1), rgb);
    }
    let (name, rgb) = match m {
        AIR => ("air", [0, 0, 0]),
        SEA => ("sea", [37, 136, 166]),
        FRESH => ("fresh water", [53, 182, 189]),
        REGOLITH => ("regolith", [146, 93, 64]),
        SAND => ("sand", [243, 211, 131]),
        _ => ("unused", [0, 0, 0]),
    };
    (name.into(), rgb)
}

// Interpolate colour noise in metres so that a change of crop does not
// reseed the tint. No perturbation is applied to geometry or composition.
fn variation(mx: f64, my: f64, seed: u32) -> f64 {
    let (x, y) = (mx / 135.0, my / 135.0);
    let f = |dx, dy| {
        f64::from(hash(x.floor() as i32 + dx, y.floor() as i32 + dy, seed)) / f64::from(u32::MAX)
    };
    let lerp = |a, b, t| a + (b - a) * t;
    lerp(
        lerp(f(0, 0), f(1, 0), x.fract()),
        lerp(f(0, 1), f(1, 1), x.fract()),
        y.fract(),
    )
}

fn skin(s: &Settings, mx: f64, my: f64, material: u8) -> u8 {
    // Offset the colour lookup near ecotones to soften 1 km cell edges.
    let jitter = |salt| {
        (variation(mx, my, s.seed ^ salt) - 0.5) * 480.
            + (variation(mx * 0.4, my * 0.4, s.seed ^ salt) - 0.5) * 350.
    };
    let x = (((mx + jitter(173)) / 1000.).floor() as i32).clamp(0, MAP_W - 1);
    let y = (((my + jitter(347)) / 1000.).floor() as i32).clamp(0, MAP_H - 1);
    let cover = s.cell(x, y).cover;
    let index = COVERS.iter().position(|c| *c == cover).unwrap();
    if index < 4 || index == 6 || material == SAND {
        return material;
    }
    let v = variation(mx, my, s.seed);
    let shade = if v < 0.27 {
        0
    } else if v < 0.5 {
        1
    } else if v < 0.73 {
        2
    } else {
        3
    };
    COVER + index as u8 * 4 + shade
}

fn water_color(m: u8, depth: f64) -> u8 {
    let band = [15., 30., 50., 80., 120., 180., 300.].partition_point(|&limit| depth >= limit);
    (if m == SEA { 40 } else { 48 }) + band as u8
}

impl Tile {
    fn sample(
        v: &Voxels,
        center: [i32; 2],
        step: i32,
        n: usize,
        bottom: Option<i32>,
    ) -> Result<Self> {
        let width = n as i32 * step;
        let start = |cell: i32, limit: i32| {
            (cell * 1000_i32 + 500 - width / 2).clamp(0, limit * 1000 - width)
        };
        let (x0, y0) = (start(center[0], MAP_W), start(center[1], MAP_H));
        Self::window(v, [x0, y0], step, n, bottom)
    }

    // A caller stitching adjacent cubes needs an exact corner. Never clamp or
    // move an explicit window, even when its neighbour touches a map edge.
    fn window(
        v: &Voxels,
        [x0, y0]: [i32; 2],
        step: i32,
        n: usize,
        bottom: Option<i32>,
    ) -> Result<Self> {
        let width = n as i32 * step;
        if !(0..=MAP_W * 1000 - width).contains(&x0) || !(0..=MAP_H * 1000 - width).contains(&y0) {
            return Err("the entire slice footprint must fit inside the region".into());
        }
        let xy = |i: usize| {
            (
                f64::from(x0) + (i % n) as f64 * f64::from(step) + f64::from(step) * 0.5,
                f64::from(y0) + (i / n) as f64 * f64::from(step) + f64::from(step) * 0.5,
            )
        };
        let dz = f64::from(step);
        let floor = if let Some(z) = bottom {
            z
        } else {
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for i in 0..n * n {
                let (x, y) = xy(i);
                let col = v.column(x, y, false);
                lo = lo.min(col.ground);
                hi = hi.max(col.ground.max(col.water_top));
            }
            let low = (lo / dz).floor() as i32;
            let high = (hi / dz).ceil() as i32;
            if high - low + 2 > n as i32 {
                return Err(format!("relief exceeds {width} m, choose a larger side or set an explicit bottom in metres").into());
            }
            (low - (n / 5) as i32).max(high + 1 - n as i32) * step
        };
        let mut blocks = vec![AIR; n * n * n];
        let mut paint = blocks.clone();
        for i in 0..n * n {
            let (x, y) = xy(i);
            let col = v.column(x, y, true);
            for z in 0..n {
                let level = f64::from(floor) + (z as f64 + 0.5) * dz;
                let m = v.mat_in(&col, level);
                let k = i + n * n * z;
                blocks[k] = m;
                paint[k] = if water(m) && level > col.ground {
                    water_color(m, col.water_top - col.ground)
                } else if voxel::is_solid(m) && level + dz > col.ground.max(col.water_top) {
                    skin(&v.s, x, y, m)
                } else {
                    m
                };
            }
        }
        if blocks.iter().all(|&m| m == AIR) {
            return Err("the requested volume is entirely air".into());
        }
        Ok(Self {
            n,
            step,
            origin: [x0, y0, floor],
            blocks,
            paint,
        })
    }

    fn at(&self, [x, y, z]: [usize; 3]) -> u8 {
        if x >= self.n || y >= self.n || z >= self.n {
            AIR
        } else {
            self.paint[(z * self.n + y) * self.n + x]
        }
    }

    fn save(
        &self,
        v: &Voxels,
        anchor_m: [i32; 2],
        dir: &Path,
        surface: bool,
        planet: serde_json::Value,
    ) -> Result<usize> {
        let s = &v.s;
        let mut raw = [0_u32; 256];
        let mut shown = raw;
        for (&m, &p) in self.blocks.iter().zip(&self.paint) {
            raw[m as usize] += 1;
            shown[p as usize] += 1;
        }
        let palette: Vec<_> = (0..=255_u8)
            .filter(|&m| raw[m as usize] + shown[m as usize] > 0)
            .map(|m| {
                let (name, rgb) = swatch(m);
                json!({"id":m,"name":name,"srgb":rgb,
                "blocks":raw[m as usize],"display_blocks":shown[m as usize]})
            })
            .collect();
        fs::create_dir(dir)?;
        fs::write(dir.join("blocks.bin"), &self.blocks)?;
        fs::write(dir.join("terrain.vox"), vox::encode(self))?;
        let (glb, quads) = mesh::encode(self);
        fs::write(dir.join("terrain.glb"), glb)?;
        preview::save(self, &dir.join("preview.png"))?;
        let mut meta = json!({
            "format":"world-physics-voxel-1","seed":s.seed,"seal":format!("{:016x}",s.seal),
            "requested_cell":anchor_m.map(|m| m / 1000),"anchor_m":anchor_m,
            "origin_m":self.origin,"step_m":self.step,"side":self.n,
            "axis":["east","south","up"],"grid":"blocks.bin","type":"u8","order":"x + side * (y + side * z)",
            "vox_axes":["east","north","up"],"glb_axes":["east","up","south"],
            "glb_origin_m":[self.origin[0]+self.n as i32*self.step/2,self.origin[1]+self.n as i32*self.step/2,self.origin[2]],
            "quads":quads,"palette":palette,
        });
        if surface {
            meta["surface"] = surface::export(v, self, dir)?;
        }
        fs::write(dir.join("tile.json"), serde_json::to_vec_pretty(&meta)?)?;
        fs::write(dir.join("LICENSE"), include_str!("../../../LICENSE"))?;
        context::save(v, self, anchor_m, dir, planet)?;
        Ok(quads)
    }
}

pub(crate) fn run(args: &[String]) -> Result<()> {
    const USAGE: &str = "usage: voxels SEED X Y NEW_DIRECTORY [METRES [SIDE [BOTTOM_M]]] [--surface | --fine [--cache DIR]]";
    let first_flag = args
        .iter()
        .position(|a| a.starts_with("--"))
        .unwrap_or(args.len());
    let (args, flags) = args.split_at(first_flag);
    if !(5..=8).contains(&args.len()) {
        return Err(USAGE.into());
    }
    let (surface, fine, cache) = match flags {
        [] => (false, false, None),
        [f] if f == "--surface" => (true, false, None),
        [f] if f == "--fine" => (true, true, None),
        [f, c, dir]
            if f == "--fine" && c == "--cache" && !dir.is_empty() && !dir.starts_with("--") =>
        {
            (true, true, Some(Path::new(dir)))
        }
        _ => return Err(USAGE.into()),
    };
    let seed = args[1].parse()?;
    let center = [args[2].parse()?, args[3].parse()?];
    if !(0..MAP_W).contains(&center[0]) || !(0..MAP_H).contains(&center[1]) {
        return Err("outside the realm (x 0..239, y 0..175)".into());
    }
    let dir = Path::new(&args[4]);
    if dir.try_exists()? {
        return Err("choose a new output directory".into());
    }
    let step = args.get(5).map(|a| a.parse()).transpose()?.unwrap_or(20);
    let n = args
        .get(6)
        .map(|a| a.parse::<usize>())
        .transpose()?
        .unwrap_or(128);
    let bottom = args.get(7).map(|a| a.parse::<i32>()).transpose()?;
    if !(1..=100).contains(&step) || !(16..=192).contains(&n) || n % 2 != 0 {
        return Err("use 1..100 metres and an even side of 16..192 voxels".into());
    }
    if bottom.is_some_and(|z| !(-6000..=12000).contains(&z)) {
        return Err("choose a bottom from -6000 to 12000 metres".into());
    }
    if let Some(root) = cache {
        if root.starts_with(dir) || (root.exists() && !root.is_dir()) {
            return Err("choose a cache directory separate from the new output directory".into());
        }
    }
    let mut v = Voxels::new(
        Arc::new(Settings::lock(seed)?),
        Spec {
            vox_m: f64::from(step),
            ..Spec::default()
        },
    );
    if fine {
        let cache = cache.map(|root| root.join(format!("{:016x}", v.s.seal)));
        if let Some(d) = &cache {
            fs::create_dir_all(d)?;
        }
        eprintln!("Sampling the 16 m erosion grid. New terrain can take several minutes.");
        v = v.with_fine(cache);
    }
    let tile = Tile::sample(&v, center, step, n, bottom)?;
    let quads = tile.save(
        &v,
        context::centre(center),
        dir,
        surface,
        serde_json::Value::Null,
    )?;
    println!(
        "World {seed} · {n}³ at {step} m · {quads} quads · {}",
        dir.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use world_physics::world::voxel::CHUNK;

    #[test]
    fn an_aligned_volume_is_the_engines_native_chunk() {
        let v = Voxels::new(
            Settings::of(22),
            Spec {
                vox_m: 40.,
                z_floor_m: -6000.,
            },
        );
        let tile = Tile::sample(&v, [0, 0], 40, CHUNK, Some(-880)).unwrap();
        assert_eq!(tile.origin, [0, 0, -880]);
        assert_eq!(tile.blocks, v.chunk(0, 0, 4).mats);
        for (&material, &appearance) in tile.blocks.iter().zip(&tile.paint) {
            assert_eq!(material == AIR, appearance == AIR);
            assert_eq!(water(material), water(appearance));
        }
        let auto = Tile::sample(&v, [88, 32], 40, 64, None).unwrap();
        assert!(auto.paint.iter().any(|&m| m >= COVER));
        assert!(auto.paint.iter().any(|&m| water(m)));
        assert!(auto.blocks[63 * 64 * 64..].iter().all(|&m| m == AIR));
        assert!(Tile::sample(&v, [88, 32], 40, CHUNK, Some(12000)).is_err());
    }

    #[test]
    fn vox_keeps_palette_indices_and_flips_the_south_axis() {
        let t = Tile {
            n: 2,
            step: 1,
            origin: [0; 3],
            blocks: Vec::new(),
            paint: vec![1, 0, 0, 0, 0, 0, 0, 16],
        };
        let bytes = vox::encode(&t);
        let number = |i: usize| u32::from_le_bytes(bytes[i..i + 4].try_into().unwrap());
        assert_eq!(&bytes[..4], b"VOX ");
        assert_eq!(number(4), 150);
        assert_eq!(number(16) as usize, bytes.len() - 20);
        assert_eq!(&bytes[20..24], b"SIZE");
        assert_eq!([number(32), number(36), number(40)], [2; 3]);
        assert_eq!(&bytes[44..48], b"XYZI");
        assert_eq!(number(56), 2);
        assert_eq!(&bytes[60..68], &[0, 1, 0, 1, 1, 0, 1, 16]);
        assert_eq!(&bytes[68..72], b"RGBA");
        assert_eq!(&bytes[80..83], &swatch(1).1);
        assert_eq!(&bytes[140..143], &swatch(16).1);
    }

    #[test]
    fn reject_invalid_options_before_creating_anything() {
        for args in [
            "voxels 22 -1 10 out",
            "voxels 22 0 176 out",
            "voxels 22 1 1 out 0",
            "voxels 22 0 0 out 1 193",
            "voxels 22 0 0 out 20 33",
            "voxels 22 1 1 .",
            "voxels 22 1 1 out --cache name",
            "voxels 22 1 1 out --fine --cache out/subdir",
            "voxels 22 1 1 out --fine --cache",
            "voxels 22 1 1 out --fine --surface",
        ] {
            let words = args
                .split_whitespace()
                .map(String::from)
                .collect::<Vec<_>>();
            assert!(run(&words).is_err());
        }
    }
}
