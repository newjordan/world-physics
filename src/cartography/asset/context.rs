//! A slice is an address in a simulated region. The selected cell and the
//! centre of the sampled cube can differ near a map boundary.
use super::{COVER, COVERS, MAP_H, MAP_W, Result, Settings, Tile, Voxels, fs, json, swatch};
use serde_json::Value;
use std::path::Path;
use world_physics::world::{
    geology::{Water, inside},
    matter::made_of,
};

pub(super) fn world(s: &Settings) -> Value {
    json!({"seed":s.seed, "seal":format!("{:016x}",s.seal), "version":s.rules.version,
          "width":MAP_W, "height":MAP_H, "cell_m":s.rules.cell_m, "origin":"northwest"})
}

// Regional chemistry is the rock recipe. The separate evolving chemical
// column simulation cannot be joined to these cells by seed.
pub(super) fn inspect(v: &Voxels, [x, y]: [i32; 2], depth: i32) -> Value {
    let s = &v.s;
    let c = s.cell(x, y);
    let mx = f64::from(x * 1000 + 500);
    let my = f64::from(y * 1000 + 500);
    let column = v.column(mx, my, true);
    let z = column.ground - f64::from(depth);
    let material = v.mat_in(&column, z);
    let rock = s.rock_under(x, y, depth);
    let recipe: Value = made_of(rock)
        .iter()
        .map(|(el, parts)| (el.sign().to_owned(), json!(parts)))
        .collect();
    let caves: Vec<_> = v
        .caves
        .iter()
        .filter(|p| p.cave.at == (x, y))
        .map(|p| {
            json!({"top_m":p.top_m,"bottom_m":p.bot_m,"mouth":p.cave.mouth,
               "flooded":p.cave.flooded,"rock":p.cave.rock.name(),"segments":p.segs.len()})
        })
        .collect();
    // Adjacent passage segments can give the same interval at a junction.
    let mut voids = column.voids;
    voids.sort_by(|a, b| {
        a.0.total_cmp(&b.0)
            .then(a.1.total_cmp(&b.1))
            .then(a.2.cmp(&b.2))
    });
    voids.dedup();
    let spans: Vec<_> = voids
        .iter()
        .map(|&(lo, hi, wet)| json!({"floor_m":lo,"ceiling_m":hi,"flooded":wet}))
        .collect();
    let downstream = if c.water == Water::Sea {
        None
    } else {
        s.down(x, y).filter(|&(a, b)| inside(a, b))
    };
    json!({
        "cell":[x,y],"biome":c.cover.name(),"elevation_m":c.height,"soil":c.soil.name(),
        "soil_depth_cm":c.earth,"temperature_c":f64::from(c.warm)/10.,
        "water":{"kind":format!("{:?}",c.water).to_lowercase(),"rain_mm_year":c.rain,
            "evapotranspiration_mm_year":c.drunk,"water_table_depth_m":c.table,
            "outflow_thousand_m3_year":c.river,"downstream":downstream},
        "regional_rock":{"depth_below_cell_m":depth,"rock":rock.name(),
                         "recipe_parts_per_thousand":recipe},
        "column":{"east_m":mx,"south_m":my,"ground_m":column.ground,"water_top_m":column.water_top,
                  "sample_m":z,"material_id":material,"material":swatch(material).0,
                  "cave_intervals":spans},
        "cave_networks":caves
    })
}

// Locate the detailed map on an exported globe. Its basis is in GLB axes
// (90° east, north, 0°). Use the same great-circle offset as Planet::dir_of_map.
pub(super) fn location(root: &Path, s: &Settings, [x, y]: [i32; 2]) -> Result<Value> {
    let paths = [root.join("planet.json"), root.join("planet/planet.json")];
    let Some(path) = paths.iter().find(|p| p.is_file()) else {
        return Ok(Value::Null);
    };
    let info: Value = serde_json::from_slice(&fs::read(path)?)?;
    let realm = &info["realm"];
    if info["seed"] != s.seed || realm["seal"] != format!("{:016x}", s.seal) {
        return Err("planet.json does not match the saved world".into());
    }
    let vector = |key: &str| serde_json::from_value::<[f64; 3]>(realm[key].clone());
    let (c, e, n) = (
        vector("glb_centre")?,
        vector("glb_east")?,
        vector("glb_north")?,
    );
    let (east, north) = (
        f64::from(2 * x + 1 - MAP_W) * 500.,
        f64::from(MAP_H - 2 * y - 1) * 500.,
    );
    let d = east.hypot(north);
    let radius = info["radius_m"]
        .as_f64()
        .filter(|&v| v > 0.)
        .ok_or("invalid planet radius")?;
    let (sin, cos) = (d / radius).sin_cos();
    let dir: [f64; 3] =
        std::array::from_fn(|i| c[i] * cos + (east * e[i] + north * n[i]) * sin / d);
    let (lat, lon) = world_physics::world::globe::lat_lon([dir[2], dir[0], dir[1]]);
    Ok(
        json!({"glb_direction":dir,"latitude_deg":lat,"longitude_deg":lon,
              "face":info["face"],"facts":info["facts"],"radius_m":radius}),
    )
}

pub(super) fn save(
    v: &Voxels,
    tile: &Tile,
    cell: [i32; 2],
    dir: &Path,
    planet: Value,
) -> Result<()> {
    let [x0, y0, z0] = tile.origin;
    let width = tile.step * tile.n as i32;
    let (x1, y1) = (x0 + width, y0 + width);
    // Include a one-cell halo around every kilometre touched by the cube.
    let mut nearby = Vec::new();
    for y in (y0 / 1000 - 1).max(0)..=((y1 - 1) / 1000 + 1).min(MAP_H - 1) {
        for x in (x0 / 1000 - 1).max(0)..=((x1 - 1) / 1000 + 1).min(MAP_W - 1) {
            let c = v.s.cell(x, y);
            nearby.push(json!([
                x,
                y,
                c.cover.name(),
                c.height,
                c.rain,
                c.river,
                v.s.rock_under(x, y, 0).name()
            ]));
        }
    }
    let glb_origin = [x0 + width / 2, y0 + width / 2, z0];
    let data = json!({"format":"world-physics-slice-1","world":world(&v.s),"planet":planet,
        "anchor":inspect(v,cell,0),"locator":"locator.png","tile":"tile.json",
        "axis":["east","south","up"],"min_m":tile.origin,"max_exclusive_m":[x1,y1,z0+width],
        "glb_origin_m":glb_origin,"side":tile.n,"step_m":tile.step,
        "fields":["x","y","biome","elevation_m","rain_mm_year","outflow_thousand_m3_year","surface_rock"],
        "neighborhood":nearby});
    fs::write(dir.join("context.json"), serde_json::to_vec_pretty(&data)?)?;
    let colors: Vec<_> =
        v.s.cells
            .iter()
            .map(|c| {
                let i = COVERS.iter().position(|&cover| cover == c.cover).unwrap();
                swatch(COVER + i as u8 * 4 + 2).1
            })
            .collect();
    const SCALE: i32 = 4;
    let mut pixels = Vec::new();
    let [cx, cy] = cell.map(|k| k * SCALE + SCALE / 2);
    let [left, top, right, bottom] = [x0, y0, x1 - 1, y1 - 1].map(|k| k * SCALE / 1000);
    for y in 0..MAP_H * SCALE {
        for x in 0..MAP_W * SCALE {
            let (dx, dy) = ((cx - x).abs(), (cy - y).abs());
            let edge = ((x == left || x == right) && (top..=bottom).contains(&y))
                || ((y == top || y == bottom) && (left..=right).contains(&x));
            let px = if dx.max(dy) <= 14 && dx.min(dy) == 0 {
                [255, 245, 216]
            } else if edge {
                [255, 114, 43]
            } else if dx.max(dy) <= 15 && dx.min(dy) == 1 {
                [20, 25, 30]
            } else {
                colors[((y / SCALE) * MAP_W + x / SCALE) as usize]
            };
            pixels.extend(px);
        }
    }
    let path = dir.join("locator.png");
    super::super::save_png(
        path.to_str().ok_or("invalid path")?,
        (MAP_W * SCALE) as u32,
        (MAP_H * SCALE) as u32,
        &pixels,
    )?;
    Ok(())
}
