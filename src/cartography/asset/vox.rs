//! MagicaVoxel 150. One model, explicit palette, no scene graph.
use super::{AIR, Tile, swatch};

fn chunk(tag: &[u8; 4], bytes: &[u8], children: &[u8]) -> Vec<u8> {
    [
        tag.as_slice(),
        &(bytes.len() as u32).to_le_bytes(),
        &(children.len() as u32).to_le_bytes(),
        bytes,
        children,
    ]
    .concat()
}

pub(super) fn encode(t: &Tile) -> Vec<u8> {
    let mut children = chunk(b"SIZE", &(t.n as u32).to_le_bytes().repeat(3), &[]);
    let mut voxels = vec![0; 4];
    for (i, &m) in t.paint.iter().enumerate() {
        if m != AIR {
            let (x, y, z) = (i % t.n, i / t.n % t.n, i / (t.n * t.n));
            voxels.extend([x as u8, (t.n - 1 - y) as u8, z as u8, m]);
        }
    }
    let count = (voxels.len() / 4 - 1) as u32;
    voxels[..4].copy_from_slice(&count.to_le_bytes());
    children.extend(chunk(b"XYZI", &voxels, &[]));
    let mut palette = Vec::with_capacity(1024);
    for index in 1..=255 {
        palette.extend(swatch(index).1);
        palette.push(255);
    }
    palette.extend([0; 4]);
    children.extend(chunk(b"RGBA", &palette, &[]));
    [
        b"VOX ".as_slice(),
        &150_u32.to_le_bytes(),
        &chunk(b"MAIN", &[], &children),
    ]
    .concat()
}
