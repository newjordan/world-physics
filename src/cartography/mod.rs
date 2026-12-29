//! Exports share the selected geological roll and a single set of locked settings.
pub(super) mod asset;
mod atlas;
pub(super) mod chemistry;
mod history;
mod survey;

use serde_json::json;
use std::{fs, io::BufWriter, path::Path};
use world_physics::{
    strata::PROVINCES,
    world::{
        ecology::{COVERS, Ecology, SOILS},
        geology::{Geology, H, ROCKS, W, at, inside, xy},
        settings::Settings,
        wonders::wonders,
    },
};

pub(super) fn run(args: &[String]) -> Result<(), String> {
    atlas::run(args)
}

fn save_png(path: &str, w: u32, h: u32, rgb: &[u8]) -> Result<(), String> {
    let file = fs::File::create(path).map_err(|e| e.to_string())?;
    let mut encoder = png::Encoder::new(BufWriter::new(file), w, h);
    encoder.set_color(png::ColorType::Rgb);
    let mut writer = encoder.write_header().map_err(|e| e.to_string())?;
    writer.write_image_data(rgb).map_err(|e| e.to_string())?;
    writer.finish().map_err(|e| e.to_string())
}

fn index<T: PartialEq>(options: &[T], needle: T) -> usize {
    options
        .iter()
        .position(|v| *v == needle)
        .expect("missing catalog entry")
}

fn export(g: &Geology, e: &Ecology, s: &Settings) -> String {
    let rocks = ROCKS.map(
        |rock| json!({"name": rock.name(), "color": atlas::rock_ink(rock), "origin": rock.made()}),
    );
    let mut markers = Vec::new();
    for w in wonders(g, e) {
        markers.push(
            json!({"type":"landmark","name":w.kind.name(),"x":w.at.0,"y":w.at.1,
            "relief_m":w.relief, "fall_m":w.fall, "flow_m3_s":w.flow, "erosion_by_ice_m":w.ice}),
        );
    }
    for gem in &s.gems {
        markers.push(json!({"type":"gem","name":gem.what.name(),"x":gem.tile.0,"y":gem.tile.1}));
    }
    for lode in &s.lodes {
        markers
            .push(json!({"type":"lode","name":lode.what.name(),"x":lode.tile.0,"y":lode.tile.1}));
    }
    let depths = [0, 50, 200, 500, 1000, 2000];
    let cells = s
        .cells
        .iter()
        .enumerate()
        .map(|(i, c)| {
            let (x, y) = xy(i);
            let down = s
                .down(x, y)
                .filter(|&(x, y)| inside(x, y))
                .map(|(x, y)| at(x, y));
            json!([
                c.height,
                c.warm,
                c.rain,
                c.earth,
                c.growth,
                c.river,
                down,
                index(&COVERS, c.cover),
                index(&SOILS, c.soil),
                index(&PROVINCES, c.province),
                depths.map(|d| index(&ROCKS, s.rock_under(x, y, d)))
            ])
        })
        .collect::<Vec<_>>();
    let w = &s.world;
    json!({
        "format":"world-physics-atlas-1", "seed":s.seed, "seal":format!("{:016x}",s.seal),
        "width": W, "height": H, "cell_m":s.rules.cell_m,
        "planet":{"year_days":w.year, "day_hours":w.day,"tilt_deg":w.tilt, "gravity_earth":w.gravity as f64/1000.},
        "rocks":rocks, "depths_m":depths, "cover":COVERS.map(|v|v.name()), "soil":SOILS.map(|v|v.name()),
        "provinces":PROVINCES.map(|v|v.name()), "markers":markers,
        "fields":["height_m","temperature_tenths_c","rain_mm_year","soil_depth_cm","growth_g_m2_year","outflow_thousand_m3_year","downstream","cover","soil","province","rock_by_depth"],
        "cells":cells, "features":asset::sites::atlas_features(s)
    }).to_string()
}

pub(super) fn build(seed: u32, out: &Path) -> Result<(), String> {
    let s = generate(seed, out)?;
    println!(
        "Seed {seed} · {} cells · seal {:016x}\nOpen {}",
        s.cells.len(),
        s.seal,
        out.join("atlas.html").display()
    );
    Ok(())
}

fn generate(seed: u32, out: &Path) -> Result<Settings, String> {
    fs::create_dir(out).map_err(|e| format!("{}: {e}", out.display()))?;
    let (g, stages) = history::simulate(seed);
    let e = Ecology::of(&g);
    let s = Settings::cut(&g, &e)?;
    let data = export(&g, &e, &s);
    let history = history::encode(seed, s.seal, stages);
    let html = include_str!("viewer.html")
        .replace("__RIVER_CODE__", include_str!("rivers.js"))
        .replace("__HISTORY_DATA__", &history)
        .replace("__WORLD_DATA__", &data.replace('<', "\\u003c"));
    atlas::draw(&g, out.join("atlas.png").to_str().ok_or("invalid path")?)?;
    for (name, bytes) in [
        ("world.bin", s.bytes()),
        ("world.json", data.into_bytes()),
        ("history.json", history.into_bytes()),
        ("atlas.html", html.into_bytes()),
    ] {
        fs::write(out.join(name), bytes).map_err(|e| format!("{name}: {e}"))?;
    }
    Ok(s)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::Value;
    use world_physics::world::geology::{N, Water};

    // Check the atlas conventions used by the offline catchment viewer
    // against the independent water budget kept by the simulation.
    #[test]
    fn river_outlets_account_for_the_saved_water_budget() {
        for seed in [22, 41] {
            let s = Settings::lock(seed).unwrap();
            assert_eq!(s.rules.cell_m, 1000);
            let marine = |i: usize| index(&COVERS, s.cells[i].cover) <= 2;
            let (mut rain, mut coast, mut edge) = (0i64, 0i64, 0i64);
            let mut tributaries = vec![0i64; N];
            for (i, c) in s.cells.iter().enumerate() {
                assert_eq!(marine(i), c.water == Water::Sea);
                if marine(i) {
                    continue;
                }
                rain += i64::from(c.rain);
                let (x, y) = xy(i);
                let flow = i64::from(c.river);
                match s.down(x, y) {
                    Some((x, y)) if marine(at(x, y)) => coast += flow,
                    Some((x, y)) => tributaries[at(x, y)] += flow,
                    None => edge += flow,
                }
            }
            for (i, c) in s.cells.iter().enumerate() {
                if !marine(i) {
                    assert!(i64::from(c.rain) + tributaries[i] >= i64::from(c.river));
                }
            }
            let w = s.water;
            assert_eq!((rain, coast, edge), (w.rain, w.to_sea, w.off_map));
            assert_eq!(rain - coast - edge, w.drunk + w.lakes + w.pans);
        }
    }

    #[test]
    fn atlas_matches_the_saved_world() {
        let g = Geology::make(22);
        let e = Ecology::of(&g);
        let s = Settings::cut(&g, &e).unwrap();
        let loaded = Settings::open(&s.bytes()).unwrap();
        let json: Value = serde_json::from_str(&export(&g, &e, &s)).unwrap();
        assert_eq!(json["seal"], format!("{:016x}", loaded.seal));
        assert_eq!(json["cells"].as_array().unwrap().len(), N);
        assert_eq!(json["fields"].as_array().unwrap().len(), 11);
        for (i, c) in loaded.cells.iter().enumerate() {
            let cell = &json["cells"][i];
            let (x, y) = xy(i);
            assert_eq!(cell[0], c.height);
            assert_eq!(cell[2], c.rain);
            assert_eq!(
                json["cover"][cell[7].as_u64().unwrap() as usize],
                c.cover.name()
            );
            let down = loaded
                .down(x, y)
                .filter(|&(x, y)| inside(x, y))
                .map(|(x, y)| at(x, y));
            assert_eq!(cell[6], json!(down));
            for (k, depth) in json["depths_m"].as_array().unwrap().iter().enumerate() {
                let rock = cell[10][k].as_u64().unwrap() as usize;
                assert_eq!(
                    json["rocks"][rock]["name"],
                    loaded
                        .rock_under(x, y, depth.as_i64().unwrap() as i32)
                        .name()
                );
            }
        }
        let markers = json["markers"].as_array().unwrap();
        assert!(!markers.is_empty());
        for m in markers {
            assert!(inside(
                m["x"].as_i64().unwrap() as i32,
                m["y"].as_i64().unwrap() as i32
            ));
        }
    }
}
