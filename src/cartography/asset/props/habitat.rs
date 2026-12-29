//! Scatter art on a previously exported tile. Both GLBs reuse the same
//! instances and geometry, only the height of each root changes.
use super::super::variation;
use super::{Buffer, Kind, Kind::*, Model, Path, Result, Value, fs, json, materials, models};
use std::io::BufReader;
use world_physics::{
    MAP_H, MAP_W, hash,
    world::{
        ecology::Cover,
        geology::Rock,
        settings::{Cell, Settings},
        voxel::{self, AIR, FRESH, SAND, SEA},
    },
};

struct Surface {
    n: usize,
    heights: Vec<f64>,
    wet: Vec<u8>,
}
impl Surface {
    fn read(dir: &Path, info: &Value, side: usize, step: i32, origin: [i32; 3]) -> Result<Self> {
        let n = 2 * side + 1;
        let base = info["height_base_m"]
            .as_f64()
            .ok_or("missing height base")?;
        let range = info["height_range_m"]
            .as_f64()
            .ok_or("missing height range")?;
        if info["format"] != "world-physics-surface-1"
            || info["side"] != n
            || info["spacing_m"].as_f64() != Some(f64::from(step) * 0.5)
            || info["origin_m"] != json!(origin[..2])
            || info["encoding"] != "uint16-le"
            || !(1.0..=100000.).contains(&range)
            || base.abs() > 100000.
        {
            return Err("unexpected height grid".into());
        }
        let data = fs::read(dir.join("height.r16"))?;
        if data.len() != 2 * n * n {
            return Err("incorrect height.r16 length".into());
        }
        let heights = data
            .as_chunks::<2>()
            .0
            .iter()
            .map(|b| {
                let q = u16::from_le_bytes(*b);
                base + f64::from(q) * range / 65535. - f64::from(origin[2])
            })
            .collect();
        let decoder = png::Decoder::new(BufReader::new(fs::File::open(dir.join("water.png"))?));
        let mut reader = decoder.read_info()?;
        let image = reader.info();
        if image.width != n as u32
            || image.height != n as u32
            || image.bit_depth != png::BitDepth::Eight
            || image.color_type != png::ColorType::Grayscale
            || image.is_animated()
        {
            return Err("expected a matching 8-bit grayscale water mask".into());
        }
        let mut wet = vec![0; n * n];
        reader.next_frame(&mut wet)?;
        if wet.iter().any(|&v| !matches!(v, 0 | 128 | 255)) {
            return Err("unknown water mask value".into());
        }
        Ok(Self { n, heights, wet })
    }

    // Same NE–SW diagonal as the exported mesh. Reject quads touching water.
    fn sample(&self, x: f64, y: f64, step: f64) -> Option<(f64, f64)> {
        let (x, y) = (x * 2., y * 2.);
        let k = x.floor() as usize + self.n * y.floor() as usize;
        let corners = [k, k + 1, k + self.n, k + self.n + 1];
        if corners.iter().any(|&i| self.wet[i] != 0) {
            return None;
        }
        let [nw, ne, sw, se] = corners.map(|i| self.heights[i]);
        let (u, v) = (x.fract(), y.fract());
        let (z, dx, dy) = if u + v <= 1. {
            (nw + u * (ne - nw) + v * (sw - nw), ne - nw, sw - nw)
        } else {
            (
                se + (1. - u) * (sw - se) + (1. - v) * (ne - se),
                se - sw,
                se - ne,
            )
        };
        Some((z, 2. * libm::sqrt(dx * dx + dy * dy) / step))
    }
}

#[derive(Clone, Copy, Default)]
struct Top {
    m: u8,
    height: usize,
}
struct Land {
    n: usize,
    step: i32,
    origin: [i32; 3],
    world: Settings,
    top: Vec<Top>,
    surface: Option<Surface>,
}

impl Land {
    fn read(dir: &Path) -> Result<Self> {
        let t: Value = serde_json::from_slice(&fs::read(dir.join("tile.json"))?)?;
        let seed: u32 = serde_json::from_value(t["seed"].clone())?;
        let n: usize = serde_json::from_value(t["side"].clone())?;
        let step: i32 = serde_json::from_value(t["step_m"].clone())?;
        let origin: [i32; 3] = serde_json::from_value(t["origin_m"].clone())?;
        if t["format"] != "world-physics-voxel-1"
            || !(16..=192).contains(&n)
            || !n.is_multiple_of(2)
            || !(1..=100).contains(&step)
        {
            return Err("expected a World Physics voxel tile".into());
        }
        let width = n as i32 * step;
        if !(0..=MAP_W * 1000 - width).contains(&origin[0])
            || !(0..=MAP_H * 1000 - width).contains(&origin[1])
            || t["glb_origin_m"] != json!([origin[0] + width / 2, origin[1] + width / 2, origin[2]])
        {
            return Err("invalid tile origin".into());
        }
        let blocks = fs::read(dir.join("blocks.bin"))?;
        if blocks.len() != n * n * n {
            return Err("incorrect blocks.bin length".into());
        }
        let mut top = vec![Top::default(); n * n];
        for (i, &m) in blocks.iter().enumerate() {
            if m != AIR {
                top[i % (n * n)] = Top {
                    m,
                    height: i / (n * n) + 1,
                }
            }
        }
        let surface = t
            .get("surface")
            .map(|s| Surface::read(dir, s, n, step, origin))
            .transpose()?;
        let world = Settings::lock(seed)?;
        if t["seal"] != format!("{:016x}", world.seal) {
            return Err("world seal mismatch".into());
        }
        Ok(Self {
            n,
            step,
            origin,
            world,
            top,
            surface,
        })
    }

    fn scatter(&self, seed: u32, kit: &[Model]) -> Vec<Placement> {
        let mut places = Vec::new();
        let radii: Vec<_> = kit.iter().map(Model::radius).collect();
        let step = f64::from(self.step);
        let half = self.n as f64 / 2.;
        for (i, top) in self.top.iter().enumerate() {
            if !voxel::is_solid(top.m) || top.height == self.n {
                continue;
            }
            let x = i % self.n;
            let y = i / self.n;
            if x == 0 || y == 0 || x + 1 == self.n || y + 1 == self.n {
                continue;
            }
            let neighbours = [i - 1, i + 1, i - self.n, i + self.n].map(|j| self.top[j]);
            let shore = neighbours.iter().any(|t| matches!(t.m, SEA | FRESH));
            let mx = self.origin[0] + x as i32 * self.step;
            let my = self.origin[1] + y as i32 * self.step;
            let random = |salt| f64::from(hash(mx, my, seed ^ salt)) / f64::from(u32::MAX);
            let u = x as f64 + 0.32 + 0.36 * random(1);
            let v = y as f64 + 0.32 + 0.36 * random(2);
            let wx = f64::from(self.origin[0]) + u * step;
            let wy = f64::from(self.origin[1]) + v * step;
            let cell = self.world.cell((wx / 1000.) as i32, (wy / 1000.) as i32);
            let vox_y = top.height as f64 * step;
            let (ground, slope) = if let Some(s) = &self.surface {
                let Some((z, slope)) = s.sample(u, v, step) else {
                    continue;
                };
                (Some(z), slope)
            } else {
                let relief = neighbours
                    .iter()
                    .map(|t| t.height.abs_diff(top.height))
                    .sum::<usize>();
                (None, relief as f64 * 0.25)
            };
            if slope > 0.8 {
                continue;
            }
            let (kind, density) = choose(cell, top.m, shore, slope, random(3));
            let patch = variation(wx, wy, seed ^ 673);
            if random(4) > density * (3.2 * patch - 0.88).max(0.04) {
                continue;
            }
            let model = kit.iter().position(|m| m.kind == kind).unwrap();
            // Keep roots on their own block, even for metre-scale crops.
            let radius = radii[model];
            let margin = 0.5 - (u.fract() - 0.5).abs().max((v.fract() - 0.5).abs());
            let limit = (step * margin / radius).min(1.4);
            let scale = limit * (0.59 + 0.4 * random(5));
            let smooth_y = ground.map(|z| z - 0.01 - scale * radius * slope * 0.65);
            places.push(Placement {
                model,
                cover: cell.cover.name(),
                material: top.m,
                x: (u - half) * step,
                z: (v - half) * step,
                vox_y,
                smooth_y,
                scale,
                yaw: std::f64::consts::TAU * random(6),
            });
        }
        places
    }
}

// These mixes describe a visual style. A climate cell drives the mix,
// while the tile supplies local relief, exposed material and shorelines.
fn choose(cell: &Cell, material: u8, shore: bool, slope: f64, roll: f64) -> (Kind, f64) {
    use Cover::*;
    let stone = match voxel::mat_rock(material) {
        Some(Rock::Basalt | Rock::Seafloor | Rock::Tuff) => Basalt,
        Some(Rock::Sandstone) if cell.rain < 500 => Hoodoo,
        _ => Granite,
    };
    let growth = (f64::from(cell.growth) / 1000.).clamp(0.32, 1.);
    if slope > 0.47 || matches!(cell.cover, Ice | BareRock) {
        return (stone, 0.043);
    }
    if shore && cell.warm > 30 && roll < 0.7 {
        return (Reed, 0.58);
    }
    if material == SAND && cell.warm > 160 && cell.rain > 450 {
        return (Palm, 0.095);
    }
    if roll < 0.08 {
        return (stone, 0.08);
    }
    match cell.cover {
        DeepSea | Shelf | Reef | Lake => (stone, 0.032),
        SaltPan | Desert => (if roll < 0.33 { Hoodoo } else { Cactus }, 0.059),
        Bog | Marsh => (if roll < 0.64 { Reed } else { Shrub }, 0.18),
        Tundra => (if roll < 0.64 { stone } else { Shrub }, 0.063),
        Steppe | Scrub => (if roll < 0.45 { stone } else { Shrub }, 0.077),
        Taiga => (if roll < 0.42 { Frost } else { Fir }, 0.16 * growth),
        Woodland | Forest | RainForest => {
            let kind = if roll < 0.23 {
                Shrub
            } else if roll < 0.46 {
                Fir
            } else if roll < 0.62 {
                Maple
            } else {
                Oak
            };
            (kind, 0.17 * growth)
        }
        Savanna | DryForest => (if roll < 0.33 { Shrub } else { Acacia }, 0.094),
        Jungle => (
            if roll < 0.21 {
                Shrub
            } else if roll < 0.65 {
                Palm
            } else {
                Oak
            },
            0.16 * growth,
        ),
        Ice | BareRock => (stone, 0.043),
    }
}

struct Placement {
    model: usize,
    cover: &'static str,
    material: u8,
    x: f64,
    z: f64,
    vox_y: f64,
    smooth_y: Option<f64>,
    scale: f64,
    yaw: f64,
}

fn scene(kit: &[Model], places: &[Placement], smooth: bool) -> Vec<u8> {
    let mut buf = Buffer::default();
    let mut meshes = Vec::new();
    let mut indices = vec![None; kit.len()];
    let mut nodes = Vec::new();
    for (i, p) in places.iter().enumerate() {
        let model = &kit[p.model];
        let mesh = *indices[p.model].get_or_insert_with(|| {
            meshes.push(model.append(&mut buf).0);
            meshes.len() - 1
        });
        let y = if smooth { p.smooth_y.unwrap() } else { p.vox_y };
        let angle = p.yaw / 2.;
        nodes.push(json!({"name":format!("{}_{i}",model.id),"mesh":mesh,
            "translation":[p.x,y,p.z],"scale":[p.scale,p.scale,p.scale],
            "rotation":[0.,libm::sin(angle),0.,libm::cos(angle)]}));
    }
    buf.glb(nodes, meshes, materials())
}

pub(super) fn run(args: &[String]) -> Result<()> {
    if !(3..=4).contains(&args.len()) {
        return Err("usage: habitat TILE NEW_DIRECTORY [PROP_SEED]".into());
    }
    let dir = Path::new(&args[2]);
    if dir.try_exists()? {
        return Err("choose a new output directory".into());
    }
    let seed: Option<u32> = args.get(3).map(|v| v.parse()).transpose()?;
    let land = Land::read(Path::new(&args[1]))?;
    let seed = seed.unwrap_or(land.world.seed);
    let kit = models(seed);
    let places = land.scatter(seed, &kit);
    let entries: Vec<_> = places
        .iter()
        .map(|p| {
            json!({
                "model": kit[p.model].id, "cover": p.cover, "material": p.material,
                "x": p.x, "z": p.z, "voxel_y": p.vox_y, "smooth_y": p.smooth_y,
                "scale": p.scale, "yaw_radians": p.yaw
            })
        })
        .collect();
    let data = json!({"format":"world-physics-habitat-1","world_seed":land.world.seed,
        "seal":format!("{:016x}",land.world.seal),"prop_seed":seed,"origin_m":land.origin,
        "side":land.n,"step_m":land.step,"glb_axes":["east","up","south"],"instances":entries});
    fs::create_dir(dir)?;
    fs::write(dir.join("placements.json"), serde_json::to_vec(&data)?)?;
    fs::write(dir.join("LICENSE"), include_str!("../../../../LICENSE"))?;
    if !places.is_empty() {
        fs::write(dir.join("habitat-voxels.glb"), scene(&kit, &places, false))?;
        if land.surface.is_some() {
            fs::write(dir.join("habitat.glb"), scene(&kit, &places, true))?
        }
    }
    println!(
        "{} placements · seed {seed} · {}",
        places.len(),
        dir.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn surface_follows_both_triangles_and_rejects_wet_quads() {
        let mut s = Surface {
            n: 2,
            heights: vec![0., 4., 8., 2.],
            wet: vec![0; 4],
        };
        assert_eq!(s.sample(0.125, 0.125, 2.).unwrap().0, 3.);
        assert_eq!(s.sample(0.375, 0.375, 2.).unwrap().0, 4.);
        s.wet[0] = 128;
        assert!(s.sample(0.375, 0.375, 2.).is_none());
    }

    #[test]
    fn only_exposed_ground_receives_props_and_its_seed_is_independent() {
        let n = 32;
        let mut land = Land {
            world: Settings::lock(22).unwrap(),
            origin: [133_000, 113_000, 0],
            n,
            step: 8,
            top: vec![
                Top {
                    m: voxel::REGOLITH,
                    height: 4
                };
                n * n
            ],
            surface: None,
        };
        let kit = models(22);
        let placements = land.scatter(22, &kit);
        assert!(!placements.is_empty());
        let overlay = scene(&kit, &placements, false);
        assert_eq!(overlay, scene(&kit, &land.scatter(22, &kit), false));
        assert_ne!(overlay, scene(&kit, &land.scatter(7, &kit), false));
        for p in placements {
            assert_eq!(p.vox_y, 32.);
            assert!(p.smooth_y.is_none());
        }
        for (m, height) in [(SEA, 5), (FRESH, 7), (AIR, 0), (voxel::REGOLITH, n)] {
            land.top.fill(Top { m, height });
            assert!(land.scatter(22, &kit).is_empty());
        }
    }
}
