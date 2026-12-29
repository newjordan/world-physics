//! A compact index into the same regional settings that the voxel CLI uses.
use super::super::{COVER, swatch};
use super::{Path, Planet, Result, fs, json, png};
use world_physics::world::{
    ecology::COVERS,
    geology::{H, ROCKS, W, xy},
};

pub(super) fn save(dir: &Path, p: &Planet) -> Result<()> {
    let s = &p.realm.s;
    let ink = COVERS.map(|c| {
        let i = COVERS.iter().position(|&v| v == c).unwrap();
        swatch(COVER + i as u8 * 4 + 2).1
    });
    let mut data = Vec::with_capacity(s.cells.len() * 3);
    let mut cells = Vec::with_capacity(s.cells.len());
    for (i, c) in s.cells.iter().enumerate() {
        let (x, y) = xy(i);
        let cover = COVERS.iter().position(|&v| v == c.cover).unwrap();
        let top = s.rock_under(x, y, 0);
        let rock = ROCKS.iter().position(|&r| r == top).unwrap();
        let alt = |dx: i32, dy: i32| {
            f64::from(
                s.cell((x + dx).clamp(0, W - 1), (y + dy).clamp(0, H - 1))
                    .height,
            )
        };
        let light = (1. + (alt(1, 1) - alt(-1, -1)) / 1450.).clamp(0.55, 1.32);
        data.extend(ink[cover].map(|v| (f64::from(v) * light).round() as u8));
        cells.push(json!([c.height, cover, rock, c.rain, c.warm]));
    }
    let info = json!({"format":"world-physics-region-1","seed":p.globe.seed,
        "seal":format!("{:016x}",s.seal),"width":W,"height":H,"cell_m":s.rules.cell_m,
        "covers":COVERS.map(|c|c.name()),"rocks":ROCKS.map(|r|r.name()),
        "fields":["height_m","cover","surface_rock","rain_mm","tenths_c"],"cells":cells});
    fs::write(dir.join("region.json"), serde_json::to_vec(&info)?)?;
    let image = png(
        W as usize,
        H as usize,
        png::ColorType::Rgb,
        png::BitDepth::Eight,
        &data,
    )?;
    fs::write(dir.join("region.png"), image)?;
    Ok(())
}
