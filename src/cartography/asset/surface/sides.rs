//! Removable cross sections for standalone scenes. The top mesh remains
//! a regular height field. Each boundary is traced clockwise from above.
use super::{Grid, Layer, Tile, Voxels, linear, swatch, voxel};

const BANDS: usize = 24;

fn vertex(layer: &mut Layer, p: [f32; 3], normal: [f32; 3], color: [f32; 3], uv: [f32; 2]) -> u32 {
    let id = layer.pos.len() as u32;
    layer.pos.push(p);
    layer.normals.push(normal);
    layer.colors.push(color);
    layer.uv.push(uv);
    id
}

// Clip a ribbon along the crop at the same point where the two triangles
// intersect. A dry endpoint becomes a single shared shore vertex.
fn water_strip(
    layer: &mut Layer,
    mut a: [f32; 3],
    mut b: [f32; 3],
    wa: f32,
    wb: f32,
    normal: [f32; 3],
    color: [f32; 3],
) {
    let (da, db) = (wa - a[1], wb - b[1]);
    if da <= 0. && db <= 0. {
        return;
    }
    if da <= 0. || db <= 0. {
        let crossing = std::array::from_fn(|k| a[k] + (b[k] - a[k]) * da / (da - db));
        if da <= 0. { a = crossing } else { b = crossing }
    }
    let mut add = |p, uv| vertex(layer, p, normal, color, uv);
    let la = add(a, [0., 1.]);
    let lb = add(b, [1., 1.]);
    let ha = if da > 0. {
        add([a[0], wa, a[2]], [0., 0.])
    } else {
        la
    };
    let hb = if db > 0. {
        add([b[0], wb, b[2]], [1., 0.])
    } else {
        lb
    };
    if ha != la {
        layer.indices.extend([ha, hb, la]);
    }
    if hb != lb {
        layer.indices.extend([hb, lb, la]);
    }
}

pub(super) fn walls(
    g: &Grid,
    t: &Tile,
    v: &Voxels,
    ground: &Layer,
    water: &Layer,
    ids: &[Option<u32>],
) -> (Layer, Layer) {
    let (mut rock, mut wet) = (Layer::default(), Layer::default());
    let n = g.n;
    let low = ground
        .pos
        .iter()
        .map(|p| p[1])
        .fold(f32::INFINITY, f32::min);
    let width = (t.step as usize * t.n) as f32;
    // For an explicit subsurface crop the floor can be far below the
    // terrain, or inside it. Limit the decorative section to a shallow cut.
    let base = if low > 0. && low < 0.25 * width {
        0.
    } else {
        low - 0.16 * width
    };
    for (edge, normal) in [[0., 0., -1.], [1., 0., 0.], [0., 0., 1.], [-1., 0., 0.]]
        .into_iter()
        .enumerate()
    {
        let index = |j: usize| match edge {
            0 => j,
            1 => n * j + n - 1,
            2 => n * n - 1 - j,
            _ => n * (n - 1 - j),
        };
        for j in 0..n {
            let i = index(j);
            let [x, h, z] = ground.pos[i];
            let mx = f64::from(t.origin[0]) + (i % n) as f64 * g.spacing;
            let my = f64::from(t.origin[1]) + (i / n) as f64 * g.spacing;
            let col = v.column(mx, my, true);
            for k in 0..=BANDS {
                let f = k as f32 / BANDS as f32;
                let y = h * (1. - f) + base * f;
                let altitude = f64::from(y) + f64::from(g.floor) - 0.01;
                let m = v.mat_in(&col, altitude);
                let material = if voxel::is_solid(m) {
                    m
                } else {
                    voxel::rock_mat(v.rock_at(mx, my, altitude))
                };
                let color = swatch(material)
                    .1
                    .map(|c| (linear(c) * (0.90 - 0.38 * f as f64)) as f32);
                let id = vertex(
                    &mut rock,
                    [x, y, z],
                    normal,
                    color,
                    [j as f32 / (n - 1) as f32, f],
                );
                if k > 0 && j > 0 {
                    let prev = id - BANDS as u32 - 1;
                    rock.indices
                        .extend([prev - 1, id - 1, prev, id - 1, id, prev]);
                }
            }
            if j == 0 {
                continue;
            }
            let other = index(j - 1);
            if g.data[i].wet == 0 && g.data[other].wet == 0 {
                continue;
            }
            // A wet point always contributes to the two-dimensional water mesh.
            let a = ids[other].unwrap() as usize;
            let b = ids[i].unwrap() as usize;
            let color = std::array::from_fn(|k| (water.colors[a][k] + water.colors[b][k]) * 0.39);
            water_strip(
                &mut wet,
                ground.pos[other],
                ground.pos[i],
                water.pos[a][1],
                water.pos[b][1],
                normal,
                color,
            );
        }
    }
    (rock, wet)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn water_sides_clip_at_shore_in_either_direction() {
        for (a, b, count) in [(1., 1., 0), (-1., 1., 3), (1., -1., 3), (-1., -1., 6)] {
            let mut layer = Layer::default();
            water_strip(
                &mut layer,
                [0., a, 0.],
                [2., b, 0.],
                0.,
                0.,
                [0., 0., -1.],
                [0.; 3],
            );
            assert_eq!(layer.indices.len(), count);
            if count == 3 {
                assert!(layer.pos.contains(&[1., 0., 0.]));
            }
            for t in layer.indices.chunks_exact(3) {
                let [p, q, r] = [t[0], t[1], t[2]].map(|i| layer.pos[i as usize]);
                assert!((q[0] - p[0]) * (r[1] - p[1]) < (q[1] - p[1]) * (r[0] - p[0]));
            }
        }
    }
}
