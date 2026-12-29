//! A continuous height field and a smooth, vertex-coloured mesh on the same
//! footprint as a voxel crop. Odd row/column pairs are voxel column centres.
mod sides;
use super::{
    Result, SAND, SEA, Tile,
    mesh::{Buffer, linear},
    skin, swatch, variation,
};
use serde_json::{Value, json};
use std::{fs, io::BufWriter, path::Path};
use world_physics::world::{
    fine,
    voxel::{self, Voxels},
};

struct Point {
    ground: f64,
    water: f64,
    wet: u8,
    rock: [u8; 3],
    cover: [u8; 3],
    grain: f32,
    frost: f32,
}

struct Grid {
    n: usize,
    spacing: f64,
    floor: i32,
    data: Vec<Point>,
}

fn write_png(
    path: &Path,
    n: usize,
    color: png::ColorType,
    depth: png::BitDepth,
    data: &[u8],
) -> Result<()> {
    let mut enc = png::Encoder::new(BufWriter::new(fs::File::create(path)?), n as u32, n as u32);
    enc.set_color(color);
    enc.set_depth(depth);
    let mut writer = enc.write_header()?;
    writer.write_image_data(data)?;
    writer.finish()?;
    Ok(())
}

// Each layer uses its own vertex index space. The water layer omits
// triangles with three dry corners, including all unused vertices.
#[derive(Default)]
struct Layer {
    pos: Vec<[f32; 3]>,
    normals: Vec<[f32; 3]>,
    colors: Vec<[f32; 3]>,
    uv: Vec<[f32; 2]>,
    indices: Vec<u32>,
}
impl Layer {
    fn append(self, buf: &mut Buffer, material: usize) -> Value {
        let position = buf.positions(&self.pos);
        let normal = buf.push(
            false,
            self.normals.into_iter().flatten().map(f32::to_le_bytes),
        );
        let color = buf.push(
            false,
            self.colors.into_iter().flatten().map(f32::to_le_bytes),
        );
        let uv = buf.uv(&self.uv);
        let indices = buf.push(true, self.indices.into_iter().map(u32::to_le_bytes));
        json!({"attributes":{"POSITION":position,"NORMAL":normal,"COLOR_0":color,"TEXCOORD_0":uv},
           "indices":indices,"material":material})
    }
}

impl Grid {
    fn sample(v: &Voxels, t: &Tile) -> Self {
        let n = 2 * t.n + 1;
        let spacing = f64::from(t.step) * 0.5;
        let mut data = Vec::with_capacity(n * n);
        for i in 0..n * n {
            let x = f64::from(t.origin[0]) + (i % n) as f64 * spacing;
            let y = f64::from(t.origin[1]) + (i / n) as f64 * spacing;
            let c = v.column(x, y, false);
            let wet = if c.water_top <= c.ground {
                0
            } else if c.water_mat == SEA {
                255
            } else {
                128
            };
            let id = if c.sand > 0.0 {
                SAND
            } else {
                voxel::rock_mat(v.rock_at(x, y, c.ground - 0.01))
            };
            // Soften geological boundaries on the smooth model. Retain the
            // unblended palette in the voxel volume and on the cut sides.
            let rock = if id == SAND {
                swatch(id).1
            } else {
                swatch(id).1.map(|c| (0.45 * f32::from(c) + 80.) as u8)
            };
            let grain = (variation(x * 2., y * 2., v.s.seed ^ 197)
                + variation(x * 8., y * 8., v.s.seed ^ 341)
                + variation(x * 22., y * 22., v.s.seed ^ 617)
                - 1.5) as f32;
            let temp = fine::smooth_cells(
                &|a, b| {
                    f64::from(
                        v.s.cell(
                            a.clamp(0, world_physics::MAP_W - 1),
                            b.clamp(0, world_physics::MAP_H - 1),
                        )
                        .warm,
                    ) / 10.
                },
                x,
                y,
            );
            let frost = if wet != 0 {
                0.
            } else {
                (1.2 - temp as f32 + grain * 2.).clamp(0., 1.)
            };
            let cover = if wet != 0 {
                rock
            } else {
                let tone = skin(&v.s, x, y, id);
                if tone == id { rock } else { swatch(tone).1 }
            };
            data.push(Point {
                ground: c.ground,
                water: c.water_top,
                wet,
                rock,
                cover,
                grain,
                frost,
            });
        }
        Self {
            n,
            spacing,
            floor: t.origin[2],
            data,
        }
    }

    fn range(&self) -> (f64, f64) {
        let mut low = f64::INFINITY;
        let mut high = f64::NEG_INFINITY;
        for p in &self.data {
            low = low.min(p.ground);
            high = high.max(p.ground);
        }
        (low.floor(), (high.ceil() - low.floor()).max(1.))
    }

    fn heights(&self) -> Vec<u16> {
        let (base, scale) = self.range();
        self.data
            .iter()
            .map(|p| ((p.ground - base) * 65535. / scale).round() as u16)
            .collect()
    }

    fn normal(&self, i: usize) -> [f32; 3] {
        let axis = |stride: usize| {
            let j = i / stride % self.n;
            let a = if j == 0 { i } else { i - stride };
            let b = if j == self.n - 1 { i } else { i + stride };
            (self.data[b].ground - self.data[a].ground) / (((b - a) / stride) as f64 * self.spacing)
        };
        let (x, y) = (axis(1), axis(self.n));
        let len = (1. + x * x + y * y).sqrt();
        [-x, 1., -y].map(|v| (v / len) as f32)
    }

    // Tint steep exposed slopes with rock, leaving the simulated material
    // grid alone. The same bytes drive the colour map and glTF vertex colours.
    fn color(&self, i: usize) -> [u8; 3] {
        let p = &self.data[i];
        let up = self.normal(i)[1];
        let fade = ((0.965 - up + p.grain * 0.09) / 0.22).clamp(0., 1.);
        let snow = p.frost * ((up - 0.72) * 5.).clamp(0., 1.);
        std::array::from_fn(|k| {
            let dry = (f32::from(p.cover[k]) * (1. - fade) + f32::from(p.rock[k]) * fade)
                * (1. + p.grain * 0.22);
            (dry * (1. - snow) + [224., 238., 245.][k] * snow).round() as u8
        })
    }

    fn vertex(&self, layer: &mut Layer, i: usize, water: bool) -> u32 {
        let p = &self.data[i];
        let (x, y) = ((i % self.n) as f64, (i / self.n) as f64);
        let shift = (self.n - 1) as f64 * 0.5;
        let level = if water { self.water_level(i) } else { p.ground };
        let pos = [
            (x - shift) * self.spacing,
            level - f64::from(self.floor),
            (y - shift) * self.spacing,
        ];
        let id = layer.pos.len() as u32;
        layer.pos.push(pos.map(|v| v as f32));
        layer
            .uv
            .push([x, y].map(|v| (v / (self.n - 1) as f64) as f32));
        let (normal, color) = if water {
            let depth = (level - p.ground).max(0.);
            let band = if p.wet == 128 { 48 } else { 40 };
            let shade = 7. * (1. - libm::exp(-depth / 85.));
            let a = swatch(band + shade.floor() as u8).1;
            let b = swatch(band + shade.ceil() as u8).1;
            (
                [0., 1., 0.],
                std::array::from_fn(|k| {
                    (f64::from(a[k]) * (1. - shade.fract()) + f64::from(b[k]) * shade.fract())
                        .round() as u8
                }),
            )
        } else {
            (self.normal(i), self.color(i))
        };
        layer.normals.push(normal);
        layer.colors.push(color.map(|c| linear(c) as f32));
        id
    }

    // Extend the water one vertex under the shore. A dry corner cannot
    // project above land. The land mesh clips the crossing at the coast.
    fn water_level(&self, i: usize) -> f64 {
        let p = &self.data[i];
        if p.wet != 0 {
            return p.water;
        }
        let (x, y) = (i % self.n, i / self.n);
        let mut level = p.ground;
        for r in y.saturating_sub(1)..=(y + 1).min(self.n - 1) {
            for c in x.saturating_sub(1)..=(x + 1).min(self.n - 1) {
                let q = &self.data[r * self.n + c];
                if q.wet != 0 {
                    level = level.min(q.water)
                }
            }
        }
        level
    }

    fn mesh(&self, t: &Tile, v: &Voxels) -> Vec<u8> {
        let mut land = Layer::default();
        let mut water = Layer::default();
        let mut water_ids = vec![None; self.data.len()];
        for i in 0..self.data.len() {
            self.vertex(&mut land, i, false);
        }
        for y in 0..self.n - 1 {
            for x in 0..self.n - 1 {
                let a = y * self.n + x;
                let b = a + self.n;
                for tri in [[a, b, a + 1], [a + 1, b, b + 1]] {
                    land.indices.extend(tri.map(|k| k as u32));
                    if tri.iter().any(|&i| self.data[i].wet != 0) {
                        for i in tri {
                            let id = *water_ids[i]
                                .get_or_insert_with(|| self.vertex(&mut water, i, true));
                            water.indices.push(id);
                        }
                    }
                }
            }
        }
        let (rock_sides, water_sides) = sides::walls(self, t, v, &land, &water, &water_ids);
        let mut buf = Buffer::default();
        let (mut nodes, mut meshes, mut materials) = (vec![], vec![], vec![]);
        for (name, layer, rough) in [
            ("Ground", land, 0.94),
            ("Water", water, 0.32),
            ("GroundSides", rock_sides, 0.94),
            ("WaterSides", water_sides, 0.32),
        ] {
            if layer.indices.is_empty() {
                continue;
            }
            let primitive = layer.append(&mut buf, materials.len());
            nodes.push(json!({"name":name,"mesh":meshes.len()}));
            meshes.push(json!({"name":name,"primitives":[primitive]}));
            materials.push(json!({"name":name,"pbrMetallicRoughness":{
                "metallicFactor":0,"roughnessFactor":rough}}));
        }
        buf.glb(nodes, meshes, materials)
    }
}

pub(super) fn export(v: &Voxels, t: &Tile, dir: &Path) -> Result<Value> {
    let g = Grid::sample(v, t);
    let (base, scale) = g.range();
    let heights = g.heights();
    let raw = heights
        .iter()
        .flat_map(|h| h.to_le_bytes())
        .collect::<Vec<_>>();
    fs::write(dir.join("height.r16"), raw)?;
    let pixels = heights
        .iter()
        .flat_map(|h| h.to_be_bytes())
        .collect::<Vec<_>>();
    write_png(
        &dir.join("height.png"),
        g.n,
        png::ColorType::Grayscale,
        png::BitDepth::Sixteen,
        &pixels,
    )?;
    let wet = g.data.iter().map(|p| p.wet).collect::<Vec<_>>();
    write_png(
        &dir.join("water.png"),
        g.n,
        png::ColorType::Grayscale,
        png::BitDepth::Eight,
        &wet,
    )?;
    let colors = (0..g.data.len())
        .flat_map(|i| g.color(i))
        .collect::<Vec<_>>();
    write_png(
        &dir.join("color.png"),
        g.n,
        png::ColorType::Rgb,
        png::BitDepth::Eight,
        &colors,
    )?;
    fs::write(dir.join("surface.glb"), g.mesh(t, v))?;
    let mut keys = v.fine_held();
    keys.sort_unstable();
    let tiles = keys
        .into_iter()
        .map(|key| {
            let t = v.tile(key).unwrap();
            json!({"key":key,"years":t.years,"settle":t.settle})
        })
        .collect::<Vec<_>>();
    Ok(
        json!({"format":"world-physics-surface-1","side":g.n,"spacing_m":g.spacing,
        "height_base_m":base,"height_range_m":scale,"raw":"height.r16","encoding":"uint16-le",
        "axis":["east","south"],"origin_m":[t.origin[0],t.origin[1]],"height":"height.png",
        "color":"color.png","mesh":"surface.glb","water":"water.png","water_values":{"dry":0,"fresh":128,"sea":255},
        "model":if v.fine.is_some(){"fine"}else{"regional"},
        "model_step_m":if v.fine.is_some(){fine::DX_M}else{voxel::CELL_M},"erosion_tiles":tiles}),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use world_physics::world::{settings::Settings, voxel::Spec};
    fn ramp(slope: f64) -> Grid {
        Grid {
            n: 3,
            spacing: 2.,
            floor: -10,
            data: (0..9)
                .map(|i| Point {
                    ground: -2. + slope * ((i % 3) as f64 - 0.25 * (i / 3) as f64),
                    wet: 0,
                    water: f64::NEG_INFINITY,
                    cover: [20; 3],
                    grain: 0.,
                    frost: 0.,
                    rock: [60; 3],
                })
                .collect(),
        }
    }

    #[test]
    fn negative_elevations_flat_tiles_and_boundary_normals() {
        let flat = ramp(0.);
        assert_eq!(flat.range(), (-2., 1.));
        assert_eq!(flat.heights(), vec![0; 9]);
        let g = ramp(2.5);
        let (base, scale) = g.range();
        for (i, q) in g.heights().iter().enumerate() {
            let z = base + scale * f64::from(*q) / 65535.;
            assert!((z - g.data[i].ground).abs() <= scale / 131070. + 1e-12);
            let [x, h, y] = g.normal(i);
            assert!((x / h + 1.25).abs() < 1e-6);
            assert!((y / h - 0.3125).abs() < 1e-6);
        }
    }

    #[test]
    fn coastline_sits_at_sea_level_and_cannot_rise_above_a_dry_vertex() {
        let mut g = ramp(2.5);
        g.data[0].water = 0.;
        g.data[0].wet = 255;
        assert_eq!(g.water_level(0), 0.);
        assert_eq!(g.water_level(1), 0.);
        assert_eq!(g.water_level(3), g.data[3].ground);
    }

    #[test]
    fn adjacent_grids_share_elevations_and_odd_samples_match_the_voxel_centres() {
        let v = Voxels::new(
            Settings::of(22),
            Spec {
                vox_m: 25.,
                ..Spec::default()
            },
        );
        let a = Tile::sample(&v, [88, 32], 25, 40, None).unwrap();
        let b = Tile::sample(&v, [89, 32], 25, 40, None).unwrap();
        let (left, right) = (Grid::sample(&v, &a), Grid::sample(&v, &b));
        assert_eq!(left.n, 81);
        for y in 0..left.n {
            assert_eq!(
                left.data[(y + 1) * left.n - 1].ground,
                right.data[y * right.n].ground
            );
        }
        for y in 0..a.n {
            for x in 0..a.n {
                let i = (2 * y + 1) * left.n + (2 * x + 1);
                let c = v.column(
                    f64::from(a.origin[0]) + (x as f64 + 0.5) * 25.,
                    f64::from(a.origin[1]) + (y as f64 + 0.5) * 25.,
                    true,
                );
                assert_eq!(left.data[i].ground, c.ground);
                assert_eq!(left.data[i].wet != 0, c.water_top > c.ground);
            }
        }
    }
}
