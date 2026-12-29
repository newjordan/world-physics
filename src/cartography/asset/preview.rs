//! Orthographic rendering of the exported voxels, with a transparent background.
use super::{AIR, Result, Tile, swatch};
use std::{fs::File, io::BufWriter, path::Path};

pub(super) fn save(t: &Tile, path: &Path) -> Result<()> {
    save_with(t, path, |m| swatch(m).1)
}

pub(super) fn save_with(t: &Tile, path: &Path, color: impl Fn(u8) -> [u8; 3]) -> Result<()> {
    let n = t.n;
    let high = t.paint.iter().rposition(|&m| m != AIR).unwrap() / (n * n) + 1;
    // A voxel's top is a diamond with a 2:1 ratio. Sample at twice
    // the final resolution and downsample in premultiplied alpha.
    let half = 2 * (512 / n).max(2);
    let pad = half * 3;
    let w = 2 * n * half + pad * 2;
    let h = (high + n) * half + pad * 2;
    let mut pixels = vec![[0u8; 4]; w * h];
    let colors: Vec<_> = (0..=255).map(color).collect();
    let mut heights = vec![0; n * n];
    for (i, &m) in t.paint.iter().enumerate() {
        if m != AIR {
            heights[i % (n * n)] = i / (n * n) + 1
        }
    }
    let shade = |m: u8, light: u32| {
        let [r, g, b] = colors[m as usize].map(|v| ((u32::from(v) * light / 100).min(255)) as u8);
        [r, g, b, 255]
    };
    for z in 0..high {
        for y in 0..n {
            for x in 0..n {
                let m = t.at([x, y, z]);
                if m == AIR {
                    continue;
                }
                let cx = pad + (n + x - y) * half;
                let ty = pad + (high - 1 - z) * half + (x + y) * half / 2;
                if t.at([x, y, z + 1]) == AIR {
                    let mut light = 108u32;
                    // Nearby higher ground occludes ambient light in a step.
                    let neighbours = [
                        (x.wrapping_sub(1), y),
                        (x + 1, y),
                        (x, y.wrapping_sub(1)),
                        (x, y + 1),
                    ];
                    let blocked = neighbours
                        .iter()
                        .filter(|&&(a, b)| a < n && b < n && heights[b * n + a] > z + 1)
                        .count() as u32;
                    for k in 1..=y.min(24) {
                        if heights[(y - k) * n + x] > z + k {
                            light = 81;
                            break;
                        }
                    }
                    light -= blocked * 6;
                    for j in 0..half {
                        let a = 2 * j.min(half - 1 - j) + 1;
                        let start = (ty + j) * w + cx;
                        pixels[start - a..start + a].fill(shade(m, light));
                    }
                }
                for (left, open, light) in [
                    (true, t.at([x, y + 1, z]) == AIR, 90),
                    (false, t.at([x + 1, y, z]) == AIR, 66),
                ] {
                    if !open {
                        continue;
                    }
                    let color = shade(m, light);
                    for i in 0..half {
                        let sx = if left { cx - 1 - i } else { cx + i };
                        let sy = ty + half - i.div_ceil(2);
                        for j in 0..half {
                            pixels[(sy + j) * w + sx] = color
                        }
                    }
                }
            }
        }
    }
    let mut out = Vec::with_capacity(w * h);
    for y in (0..h).step_by(2) {
        for x in (0..w).step_by(2) {
            let mut sum = [0_u32; 3];
            let mut count = 0;
            for d in [0, 1, w, w + 1] {
                let p = pixels[y * w + x + d];
                if p[3] > 0 {
                    for c in 0..3 {
                        sum[c] += u32::from(p[c])
                    }
                    count += 1;
                }
            }
            out.extend(sum.map(|a| (a / count.max(1)) as u8));
            out.push((count * 255 / 4) as u8);
        }
    }
    let mut enc = png::Encoder::new(
        BufWriter::new(File::create(path)?),
        (w / 2) as u32,
        (h / 2) as u32,
    );
    enc.set_color(png::ColorType::Rgba);
    let mut writer = enc.write_header()?;
    writer.write_image_data(&out)?;
    writer.finish()?;
    Ok(())
}
