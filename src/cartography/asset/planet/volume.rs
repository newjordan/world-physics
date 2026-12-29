//! Raw cells sample the actual 3D planet at voxel centres. At orbital scale
//! the oceans are thinner than a block. Paint the exposed shell by direction
//! before cutting the octant, so newly exposed faces show the real interior.
use super::{
    AIR, Buffer, Path, Planet, Result, Rgb, Sample, Tile, V3, Value, fs, json, paint, par_map, vox,
    voxel,
};
use world_physics::world::globe::norm;

const N: usize = 112;
const R: f64 = (N / 2 - 1) as f64;

fn centre(i: usize) -> V3 {
    let at = |j: usize| (j % N) as f64 + 0.5 - N as f64 / 2.;
    [at(i / N), at(i), at(i / (N * N))]
}

fn color(id: u8) -> Rgb {
    if id >= 128 {
        return paint::swatch(id);
    }
    match id {
        voxel::MANTLE => [119, 51, 43],
        voxel::TRANSITION => [202, 84, 43],
        voxel::LOWER_MANTLE => [172, 57, 34],
        voxel::CORE => [251, 147, 38],
        voxel::INNER_CORE => [255, 231, 133],
        _ => super::super::swatch(id).1,
    }
}

fn label(id: u8) -> String {
    match id {
        voxel::MANTLE => "upper mantle",
        voxel::TRANSITION => "transition zone",
        voxel::LOWER_MANTLE => "lower mantle",
        voxel::CORE => "outer core",
        voxel::INNER_CORE => "inner core",
        _ => return super::super::swatch(id).0,
    }
    .to_string()
}

fn outside(i: usize, blocks: &[u8]) -> bool {
    [1, N, N * N].into_iter().any(|d| {
        let k = i / d % N;
        k == 0 || k + 1 == N || blocks[i + d] == AIR || blocks[i - d] == AIR
    })
}

pub(super) fn save(dir: &Path, p: &Planet, warmth_k: f64) -> Result<Value> {
    let pitch = p.radius_m / R;
    let blocks = par_map(N * N * N, |i| p.mat_at(centre(i).map(|v| v * pitch)));
    let painted = par_map(blocks.len(), |i| {
        if blocks[i] != AIR && outside(i, &blocks) {
            let d = norm(centre(i));
            paint::tint(p, d, Sample::at(p, d), warmth_k).index()
        } else {
            blocks[i]
        }
    });
    let mut t = Tile {
        n: N,
        step: 1,
        origin: [0; 3],
        blocks,
        paint: painted,
    };
    fs::write(dir.join("materials.bin"), &t.blocks)?;
    fs::write(dir.join("planet.vox"), vox::encode_with(&t, color))?;
    for (i, m) in t.paint.iter_mut().enumerate() {
        if centre(i).iter().all(|&x| x > 0.) {
            *m = AIR
        }
    }
    fs::write(dir.join("cutaway.vox"), vox::encode_with(&t, color))?;
    let mut buf = Buffer::default();
    let (part, quads) = buf.painted(&t, (1. / R) as f32, N as f32 / 2., color);
    let material = json!({"name":"Interior","pbrMetallicRoughness":{"metallicFactor":0.,"roughnessFactor":0.94}});
    let mesh = json!({"name":"Cutaway","primitives":[part]});
    let glb = buf.glb(
        vec![json!({"name":"Cutaway","mesh":0})],
        vec![mesh],
        vec![material],
    );
    fs::write(dir.join("cutaway.glb"), glb)?;
    let mut counts = [0usize; 256];
    for &id in &t.blocks {
        counts[id as usize] += 1
    }
    let labels: Vec<_> = (0..=255u8)
        .filter(|&m| counts[m as usize] > 0)
        .map(|m| json!({"id":m,"name":label(m),"count":counts[m as usize],"srgb":color(m)}))
        .collect();
    Ok(
        json!({"side":N,"step_m":pitch,"radius_blocks":R,"cutaway_quads":quads,
        "grid":"materials.bin","axes":["90E","0E","north"],"vox_axes":["90E","180E","north"],
        "materials":labels}),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn orbital_skin_does_not_bleed_between_rows_or_into_the_core() {
        let mut blocks = vec![voxel::MANTLE; N * N * N];
        let mid = N / 2;
        let i = mid + N * (mid + N * mid);
        assert_eq!(centre(i), [0.5; 3]);
        assert_eq!(centre(i + 1), [0.5, 1.5, 0.5]);
        assert_eq!(centre(i + N), [1.5, 0.5, 0.5]);
        assert_eq!(centre(i + N * N), [0.5, 0.5, 1.5]);
        assert!(outside(i - mid, &blocks));
        assert!(!outside(i, &blocks));
        blocks[i] = AIR;
        assert!(outside(i + N, &blocks));
        assert!(!outside(i + N + 1, &blocks));
    }
}
