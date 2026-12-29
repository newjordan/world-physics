//! A closed UV sphere. Longitudes share normals across the texture seam,
//! and each polar triangle has its own U coordinate at the pole.
use super::{Buffer, Planet, Sample, V3, direction, gltf, json, par_map};
use world_physics::world::globe::{cross, norm};

const SEGMENTS: usize = 256;
const BANDS: usize = SEGMENTS / 2;
const RING: usize = SEGMENTS + 1;
const NORTH: usize = (BANDS - 1) * RING;
const SOUTH: usize = NORTH + SEGMENTS;
const COUNT: usize = SOUTH + SEGMENTS;

fn uv(i: usize) -> [f32; 2] {
    if i >= NORTH {
        [
            ((i - NORTH) % SEGMENTS) as f32 / SEGMENTS as f32 + 0.5 / SEGMENTS as f32,
            if i >= SOUTH { 1. } else { 0. },
        ]
    } else {
        [
            (i % RING) as f32 / SEGMENTS as f32,
            (i / RING + 1) as f32 / BANDS as f32,
        ]
    }
}

fn triangles() -> Vec<[usize; 3]> {
    let mut result = Vec::with_capacity(2 * (BANDS - 1) * SEGMENTS);
    for j in 0..BANDS - 2 {
        for i in 0..SEGMENTS {
            let a = i + j * RING;
            let b = a + RING;
            result.extend([[a, b, a + 1], [a + 1, b, b + 1]]);
        }
    }
    for i in 0..SEGMENTS {
        let last = (BANDS - 2) * RING + i;
        result.extend([[NORTH + i, i, i + 1], [last, SOUTH + i, last + 1]]);
    }
    result
}

fn welded(i: usize) -> usize {
    if i >= SOUTH {
        SOUTH
    } else if i >= NORTH {
        NORTH
    } else if i % RING == SEGMENTS {
        i - SEGMENTS
    } else {
        i
    }
}
fn normals(verts: &[V3], triangles: &[[usize; 3]]) -> Vec<V3> {
    let mut acc = vec![[0.; 3]; COUNT];
    for tri in triangles {
        let [a, b, c] = tri.map(|i| verts[i]);
        let sub = |v: V3| std::array::from_fn(|k| v[k] - a[k]);
        let n = cross(sub(b), sub(c));
        for &i in tri {
            let s = &mut acc[welded(i)];
            for k in 0..3 {
                s[k] += n[k]
            }
        }
    }
    (0..COUNT).map(|i| norm(acc[welded(i)])).collect()
}

pub(super) fn model(p: &Planet, color: &[u8], mr: &[u8]) -> (Vec<u8>, usize) {
    let coords: Vec<_> = (0..COUNT).map(uv).collect();
    let verts = par_map(COUNT, |i| {
        let [u, v] = coords[i].map(f64::from);
        let d = direction(u, v);
        let r = Sample::at(p, d).radius(p.radius_m);
        gltf(d).map(|v| v * r)
    });
    let tris = triangles();
    let normals = normals(&verts, &tris);
    let mut buf = Buffer::default();
    let pos = buf.positions(
        &verts
            .iter()
            .map(|v| v.map(|x| x as f32))
            .collect::<Vec<_>>(),
    );
    let normal = buf.push(
        false,
        normals
            .into_iter()
            .flatten()
            .map(|x| (x as f32).to_le_bytes()),
    );
    let texture = buf.uv(&coords);
    let indices = buf.push(
        true,
        tris.iter().flatten().map(|&x| (x as u32).to_le_bytes()),
    );
    let material = json!({"name":"Ocean and land","pbrMetallicRoughness":{
        "baseColorTexture":{"index":0},"metallicRoughnessTexture":{"index":1},
        "metallicFactor":0.0,"roughnessFactor":1.0}});
    let mesh = json!({"name":"Planet","primitives":[{"attributes":{"POSITION":pos,"NORMAL":normal,"TEXCOORD_0":texture},"indices":indices,"material":0}]});
    let node =
        json!({"name":"Planet","mesh":0,"extras":{"radius_m":p.radius_m,"seed":p.globe.seed}});
    (
        buf.textured(vec![node], vec![mesh], vec![material], &[color, mr]),
        tris.len(),
    )
}

/// A transparent orthographic sprite looking down over the detailed realm.
/// Supersample the disk edge in premultiplied alpha.
pub(super) fn preview(p: &Planet, rgb: &[u8], mask: &[u8]) -> super::Result<Vec<u8>> {
    use super::{HEIGHT, WIDTH};
    use world_physics::world::globe::{dot, lat_lon};
    const SIZE: usize = 512;
    let light = norm([-0.7, 0.6, 0.91]);
    let half = norm([light[0], light[1], light[2] + 1.]);
    let mut out = Vec::with_capacity(SIZE * SIZE * 4);
    for i in 0..SIZE * SIZE {
        let mut sum = [0.; 3];
        let mut alpha = 0_u32;
        for dx in [0.25, 0.75] {
            for dy in [0.25, 0.75] {
                let x = ((i % SIZE) as f64 + dx - 256.) / 252.;
                let y = (256. - (i / SIZE) as f64 - dy) / 252.;
                let zz = 1. - x * x - y * y;
                if zz <= 0. {
                    continue;
                }
                let z = zz.sqrt();
                let d = std::array::from_fn(|k| x * p.east[k] + y * p.north[k] + z * p.realm_at[k]);
                let (lat, lon) = lat_lon(d);
                let u = ((lon / 360. + 0.5) * WIDTH as f64) as usize % WIDTH;
                let v = (((0.5 - lat / 180.) * HEIGHT as f64) as usize).min(HEIGHT - 1);
                let k = u + v * WIDTH;
                let diffuse = (0.34 + 0.8 * dot(light, [x, y, z])).clamp(0.19, 1.14);
                let glow = (1. - z).powi(4);
                let sun = if mask[k] == 0 {
                    0.
                } else {
                    dot(half, [x, y, z]).max(0.).powi(80) * 71.
                };
                for c in 0..3 {
                    sum[c] +=
                        f64::from(rgb[3 * k + c]) * diffuse + sun + [46., 107., 144.][c] * glow;
                }
                alpha += 1;
            }
        }
        out.extend(sum.map(|s| (s / f64::from(alpha.max(1))).round() as u8));
        out.push((alpha * 255 / 4) as u8);
    }
    super::png(SIZE, SIZE, png::ColorType::Rgba, png::BitDepth::Eight, &out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;
    use world_physics::world::globe::dot;

    #[test]
    fn globe_is_watertight_and_faces_outward_with_no_polar_slivers() {
        let tris = triangles();
        let vertices: Vec<_> = (0..COUNT)
            .map(|i| {
                let [u, v] = uv(i).map(f64::from);
                gltf(direction(u, v))
            })
            .collect();
        let mut edges = BTreeMap::new();
        let n = normals(&vertices, &tris);
        for (i, &v) in vertices.iter().enumerate() {
            assert_eq!(v, vertices[welded(i)]);
            assert_eq!(n[i], n[welded(i)]);
            assert!(dot(v, n[i]) > 0.999);
        }
        for t in tris {
            let [a, b, c] = t.map(|i| vertices[i]);
            assert!(dot(a, cross(b, c)) > 1e-10);
            for k in 0..3 {
                let i = t[k];
                let j = t[(k + 1) % 3];
                assert!((uv(i)[0] - uv(j)[0]).abs() <= 1. / SEGMENTS as f32);
                assert!(edges.insert((welded(i), welded(j)), true).is_none());
            }
        }
        for &(a, b) in edges.keys() {
            assert!(edges.contains_key(&(b, a)))
        }
    }
}
