//! Greedy surface extraction. The engine uses east/south/up, a left-handed
//! basis. Swapping the second and third axes for glTF reverses winding.
use super::{AIR, Tile, swatch, water};
use serde_json::{Value, json};
use std::collections::BTreeMap;

#[derive(Debug)]
struct Face {
    axis: usize,
    positive: bool,
    start: [usize; 3],
    width: usize,
    height: usize,
}

fn emit_faces(tile: &Tile, mut emit: impl FnMut(u8, Face)) {
    let n = tile.n;
    let mut mask = vec![AIR; n * n];
    for axis in 0..3 {
        let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
        for positive in [false, true] {
            for slice in 0..n {
                let mut p = [0; 3];
                p[axis] = slice;
                for (i, entry) in mask.iter_mut().enumerate() {
                    p[u] = i % n;
                    p[v] = i / n;
                    let m = tile.at(p);
                    let mut q = p;
                    q[axis] = if positive {
                        slice + 1
                    } else {
                        slice.wrapping_sub(1)
                    };
                    let neighbour = tile.at(q);
                    // A rock against water keeps its face so the water node
                    // can be hidden. Only the exposed skin of water is drawn.
                    *entry = if m != AIR && (neighbour == AIR || (!water(m) && water(neighbour))) {
                        m
                    } else {
                        AIR
                    };
                }
                for i in 0..n * n {
                    let m = mask[i];
                    if m == AIR {
                        continue;
                    }
                    let (x, y) = (i % n, i / n);
                    let mut width = 1;
                    while x + width < n && mask[i + width] == m {
                        width += 1
                    }
                    let mut height = 1;
                    while y + height < n {
                        let j = i + n * height;
                        if mask[j..j + width].iter().any(|&k| k != m) {
                            break;
                        }
                        height += 1;
                    }
                    for row in 0..height {
                        let j = i + row * n;
                        mask[j..j + width].fill(AIR);
                    }
                    let mut start = [0; 3];
                    start[axis] = slice + usize::from(positive);
                    start[u] = x;
                    start[v] = y;
                    emit(
                        m,
                        Face {
                            axis,
                            positive,
                            start,
                            width,
                            height,
                        },
                    );
                }
            }
        }
    }
}

#[derive(Default)]
struct Geometry {
    pos: Vec<[f32; 3]>,
    normals: Vec<[f32; 3]>,
    indices: Vec<u32>,
}

fn gltf<T: Copy>([x, y, z]: [T; 3]) -> [T; 3] {
    [x, z, y]
}

impl Geometry {
    fn add(&mut self, t: &Tile, f: Face) {
        let offset = self.pos.len() as u32;
        let mut normal = [0.; 3];
        normal[f.axis] = if f.positive { 1. } else { -1. };
        for (du, dv) in [(0, 0), (f.width, 0), (f.width, f.height), (0, f.height)] {
            let mut p = f.start;
            p[(f.axis + 1) % 3] += du;
            p[(f.axis + 2) % 3] += dv;
            let mut point = p.map(|x| x as f32);
            point[0] -= t.n as f32 / 2.;
            point[1] -= t.n as f32 / 2.;
            self.pos.push(gltf(point).map(|x| x * t.step as f32));
            self.normals.push(gltf(normal));
        }
        let order = if f.positive {
            [0, 2, 1, 0, 3, 2]
        } else {
            [0, 1, 2, 0, 2, 3]
        };
        self.indices.extend(order.map(|j| j + offset));
    }
}

#[derive(Default)]
pub(super) struct Buffer {
    bytes: Vec<u8>,
    views: Vec<Value>,
    accessors: Vec<Value>,
}
impl Buffer {
    pub(super) fn push(&mut self, indices: bool, words: impl Iterator<Item = [u8; 4]>) -> usize {
        let offset = self.bytes.len();
        self.bytes.extend(words.flatten());
        let len = self.bytes.len() - offset;
        let id = self.views.len();
        self.views.push(json!({"buffer":0,"byteOffset":offset,"byteLength":len,"target":if indices {34963}else{34962}}));
        self.accessors.push(
            json!({"bufferView":id,"componentType":if indices{5125}else{5126},
            "type":if indices{"SCALAR"}else{"VEC3"},"count":if indices{len/4}else{len/12}}),
        );
        id
    }
}

/// IEC sRGB palette bytes become linear baseColorFactor components.
pub(super) fn linear(c: u8) -> f64 {
    let s = f64::from(c) / 255.;
    if s <= 0.04045 {
        s / 12.92
    } else {
        libm::pow((s + 0.055) / 1.055, 2.4)
    }
}

pub(super) fn encode(t: &Tile) -> (Vec<u8>, usize) {
    let mut parts = BTreeMap::<u8, Geometry>::new();
    emit_faces(t, |m, f| parts.entry(m).or_default().add(t, f));
    let mut buf = Buffer::default();
    let mut materials = Vec::new();
    let mut groups = [Vec::new(), Vec::new()];
    let mut count = 0;
    for (id, g) in parts {
        let pos = buf.positions(&g.pos);
        let normal = buf.push(false, g.normals.into_iter().flatten().map(f32::to_le_bytes));
        count += g.indices.len() / 6;
        let indices = buf.push(true, g.indices.into_iter().map(u32::to_le_bytes));
        let (name, rgb) = swatch(id);
        let [r, g, b] = rgb.map(linear);
        groups[usize::from(water(id))].push(json!({"attributes":{"POSITION":pos,"NORMAL":normal},
            "indices":indices,"material":materials.len()}));
        materials.push(json!({"name":name,"extras":{"palette_id":id},
            "pbrMetallicRoughness":{"baseColorFactor":[r,g,b,1.0],"metallicFactor":0,
            "roughnessFactor":if water(id){0.32}else{0.94}}}));
    }
    let mut meshes = Vec::new();
    let mut nodes = Vec::new();
    for (name, parts) in ["Terrain", "Water"].into_iter().zip(groups) {
        if !parts.is_empty() {
            nodes.push(json!({"name":name,"mesh":meshes.len()}));
            meshes.push(json!({"name":name,"primitives":parts}));
        }
    }
    (buf.glb(nodes, meshes, materials), count)
}

impl Buffer {
    /// One draw per prop, even with a detailed palette. Faces must be
    /// merged before colours are baked or the palette boundaries disappear.
    pub(super) fn prop(
        &mut self,
        t: &Tile,
        pitch: f32,
        color: impl Fn(u8) -> [u8; 3],
    ) -> (Value, usize) {
        self.painted(t, pitch, 0., color)
    }

    pub(super) fn painted(
        &mut self,
        t: &Tile,
        pitch: f32,
        origin_y: f32,
        color: impl Fn(u8) -> [u8; 3],
    ) -> (Value, usize) {
        let mut g = Geometry::default();
        let mut colors = Vec::new();
        emit_faces(t, |id, f| {
            g.add(t, f);
            colors.extend([color(id).map(|c| linear(c) as f32); 4]);
        });
        for p in &mut g.pos {
            p[1] -= origin_y;
            *p = p.map(|v| v * pitch);
        }
        let position = self.positions(&g.pos);
        let normal = self.push(false, g.normals.into_iter().flatten().map(f32::to_le_bytes));
        let color = self.push(false, colors.into_iter().flatten().map(f32::to_le_bytes));
        let count = g.indices.len() / 6;
        let indices = self.push(true, g.indices.into_iter().map(u32::to_le_bytes));
        (
            json!({"attributes":{"POSITION":position,"NORMAL":normal,"COLOR_0":color},
            "indices":indices,"material":0}),
            count,
        )
    }

    pub(super) fn positions(&mut self, positions: &[[f32; 3]]) -> usize {
        let mut lo = [f32::INFINITY; 3];
        let mut hi = [f32::NEG_INFINITY; 3];
        for p in positions {
            for i in 0..3 {
                lo[i] = lo[i].min(p[i]);
                hi[i] = hi[i].max(p[i]);
            }
        }
        let pos = self.push(
            false,
            positions.iter().flatten().copied().map(f32::to_le_bytes),
        );
        self.accessors[pos]["min"] = json!(lo);
        self.accessors[pos]["max"] = json!(hi);
        pos
    }
    pub(super) fn uv(&mut self, coords: &[[f32; 2]]) -> usize {
        let id = self.push(
            false,
            coords.iter().flatten().copied().map(f32::to_le_bytes),
        );
        self.accessors[id]["type"] = json!("VEC2");
        self.accessors[id]["count"] = json!(coords.len());
        id
    }
    pub(super) fn glb(
        self,
        nodes: Vec<Value>,
        meshes: Vec<Value>,
        materials: Vec<Value>,
    ) -> Vec<u8> {
        self.textured(nodes, meshes, materials, &[])
    }

    /// Embed PNG images in the same aligned BIN chunk as the geometry.
    /// Textures are indexed in image order. Longitude repeats, latitude clamps.
    pub(super) fn textured(
        mut self,
        nodes: Vec<Value>,
        meshes: Vec<Value>,
        materials: Vec<Value>,
        images: &[&[u8]],
    ) -> Vec<u8> {
        let first = self.views.len();
        for image in images {
            self.views
                .push(json!({"buffer":0, "byteOffset":self.bytes.len(),"byteLength":image.len()}));
            self.bytes.extend_from_slice(image);
            self.bytes.resize(self.bytes.len().next_multiple_of(4), 0);
        }
        let buf = self;
        let mut doc = json!({"asset":{"version":"2.0","generator":"World Physics","copyright":"World Physics contributors and angelX contributors (MIT)"},
        "scene":0,"scenes":[{"nodes":(0..nodes.len()).collect::<Vec<_>>()}],"nodes":nodes,"meshes":meshes,
        "materials":materials,"buffers":[{"byteLength":buf.bytes.len()}],"bufferViews":buf.views,"accessors":buf.accessors});
        if !images.is_empty() {
            doc["samplers"] =
                json!([{"wrapS":10497,"wrapT":33071,"magFilter":9729,"minFilter":9987}]);
            doc["images"] = Value::Array(
                (0..images.len())
                    .map(|i| json!({"bufferView":first+i, "mimeType":"image/png"}))
                    .collect(),
            );
            doc["textures"] = Value::Array(
                (0..images.len())
                    .map(|i| json!({"sampler":0,"source":i}))
                    .collect(),
            );
        }
        let mut text = serde_json::to_vec(&doc).unwrap();
        while !text.len().is_multiple_of(4) {
            text.push(b' ')
        }
        let mut glb = Vec::new();
        glb.extend(b"glTF");
        glb.extend(2_u32.to_le_bytes());
        glb.extend(((28 + text.len() + buf.bytes.len()) as u32).to_le_bytes());
        for (tag, bytes) in [(b"JSON", text), (b"BIN\0", buf.bytes)] {
            glb.extend((bytes.len() as u32).to_le_bytes());
            glb.extend(tag);
            glb.extend(bytes);
        }
        glb
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cube_has_six_rectangles_with_outward_faces_and_metre_scale() {
        let t = Tile {
            n: 8,
            step: 3,
            origin: [0; 3],
            blocks: vec![],
            paint: vec![16; 512],
        };
        let mut geo = Geometry::default();
        emit_faces(&t, |id, face| {
            assert_eq!(id, 16);
            geo.add(&t, face);
        });
        assert_eq!(geo.indices.len(), 36);
        for tri in geo.indices.chunks_exact(3) {
            let a = geo.pos[tri[0] as usize];
            let b = geo.pos[tri[1] as usize];
            let c = geo.pos[tri[2] as usize];
            let normal = geo.normals[tri[0] as usize];
            for i in 0..3 {
                let (u, v) = ((i + 1) % 3, (i + 2) % 3);
                let cross = (b[u] - a[u]) * (c[v] - a[v]) - (b[v] - a[v]) * (c[u] - a[u]);
                assert_eq!(cross, normal[i] * 24. * 24.);
                assert!(normal[i] * (a[i] - [0., 12., 0.][i]) >= 0.);
            }
        }
        let (bytes, count) = encode(&t);
        assert_eq!(count, 6);
        assert_eq!(&bytes[..4], b"glTF");
        assert_eq!(
            u32::from_le_bytes(bytes[8..12].try_into().unwrap()) as usize,
            bytes.len()
        );
        let len = u32::from_le_bytes(bytes[12..16].try_into().unwrap()) as usize;
        assert_eq!(len % 4, 0);
        let doc: Value = serde_json::from_slice(&bytes[20..20 + len]).unwrap();
        assert_eq!(doc["accessors"][0]["min"], json!([-12., 0., -12.]));
        assert_eq!(doc["accessors"][0]["max"], json!([12., 24., 12.]));
        assert_eq!(doc["buffers"][0]["byteLength"], bytes.len() - len - 28);
    }

    #[test]
    fn submerged_rock_keeps_its_face_but_water_has_no_internal_faces() {
        let t = Tile {
            n: 2,
            step: 1,
            origin: [0; 3],
            blocks: vec![],
            paint: vec![16, 17, 16, 17, 40, 41, 40, 41],
        };
        let mut areas = [0; 2];
        emit_faces(&t, |id, f| {
            areas[usize::from(water(id))] += f.width * f.height
        });
        assert_eq!(areas, [16, 12]);
    }
}
