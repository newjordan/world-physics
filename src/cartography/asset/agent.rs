//! A local JSON Lines interface. Each session pins one saved region.
//! stdout is exclusively the protocol, including when a request fails.
use super::super::survey::Survey;
use super::sites::{Cell, Feature, find, summary, valid};
use super::{Arc, Path, Result, Settings, Spec, Tile, Voxels, context, fs, json, planet};
use serde::Deserialize;
use serde_json::Value;
use std::io::{self, BufRead, Write};
use world_physics::world::{
    cosmos::{Cosmos, Disc},
    globe::Globe,
    voxel_planet::{self, Planet},
};

#[derive(Deserialize)]
#[serde(tag = "op", rename_all = "snake_case", deny_unknown_fields)]
enum Request {
    Help {},
    Create {
        seed: u32,
    },
    Biomes {},
    Catchment {
        cell: Cell,
    },
    Irrigate {
        source: Cell,
        field: Cell,
        mm_year: u32,
    },
    Find {
        biome: Option<String>,
        feature: Option<Feature>,
        near: Option<Cell>,
        limit: Option<usize>,
    },
    Inspect {
        cell: Cell,
        depth_m: Option<i32>,
    },
    Probe {
        points_m: Vec<Vec<f64>>,
    },
    Slice {
        out: String,
        origin_m: Option<[i32; 3]>,
        cell: Option<Cell>,
        biome: Option<String>,
        feature: Option<Feature>,
        near: Option<Cell>,
        step_m: Option<i32>,
        side: Option<usize>,
        bottom_m: Option<i32>,
        surface: Option<bool>,
    },
    Planet {
        face: Option<usize>,
    },
    Chemistry {
        spacing_km: Option<i32>,
    },
    Survey {
        spacing_km: Option<i32>,
    },
    Assay {
        metric: String,
        map: Option<bool>,
        depth_m: Option<f64>,
        limit: Option<usize>,
        spacing_km: Option<i32>,
    },
    Core {
        at_km: [i32; 2],
        depth_m: Option<f64>,
        bed: Option<usize>,
        spacing_km: Option<i32>,
    },
}

fn help() -> Value {
    json!({
        "protocol":"world-physics-agent-1","coordinates":"[x,y] km cells east and south of the northwest corner",
        "examples":[{"op":"create","seed":22},{"op":"biomes"},{"op":"find","biome":"forest","near":[120,88],"limit":3},
        {"op":"find","feature":"flooded_cave"},{"op":"inspect","cell":[120,88],"depth_m":50},
        {"op":"slice","biome":"forest","out":"forest","surface":true},
        {"op":"slice","cell":[120,88],"step_m":20,"side":64,"out":"sample"},
        {"op":"slice","origin_m":[120468,88468,37],"side":64,"step_m":1,"out":"exact"},
        {"op":"probe","points_m":[[120500,88500],[120500.5,88500.5,68.5]]},
        {"op":"catchment","cell":[111,89]}, {"op":"irrigate","source":[111,89],"field":[120,88],"mm_year":100},
        {"op":"planet","face":32},{"op":"chemistry","spacing_km":24},{"op":"survey"},
        {"op":"assay","metric":"Cu","limit":1},{"op":"assay","metric":"Li","depth_m":137,"map":true},
        {"op":"core","at_km":[180,12],"depth_m":137}],
        "chemical_grid":"Independent cores. Use survey to list coordinates and metrics. In a world directory spacing_km defaults to 24. A cores.json session allows only help, survey, assay and core.",
        "features":["river","cave","dry_cave","flooded_cave"],"limits":{"step_m":[1,100],"even_side":[16,192],"bottom_m":[-6000,12000],
        "depth_m":[0,10000],"limit":[1,100],"face":[16,planet::MAX_FACE],"spacing_km":[4,48]},
        "selection":"Use cell, biome/feature with optional near, or an exact origin_m [east,south,up]. Slice out must be a new folder name.",
        "probe":"Supply 1..1024 points_m as [east,south] at ground level or [east,south,up] with an altitude in -20000..32000 m."
    })
}

struct Session<'a> {
    root: &'a Path,
    region: Option<Voxels>,
    cores_file: bool,
    survey: Option<Survey>,
}

impl Session<'_> {
    fn region(&mut self) -> Result<&Voxels> {
        if self.cores_file {
            return Err("a cores file supports only help, survey, assay and core".into());
        }
        if self.region.is_none() {
            let file = self.root.join("world.bin");
            if !file.try_exists()? {
                return Err(
                    "no world.bin; use create with a new directory or open a saved world".into(),
                );
            }
            let s = Settings::open(&fs::read(file)?)?;
            self.region = Some(Voxels::new(Arc::new(s), Spec::default()));
        }
        Ok(self.region.as_ref().unwrap())
    }

    // Pin one chemical grid for repeated queries. Switching spacing replaces
    // the cached grid only after validation, without touching the region.
    fn survey(&mut self, spacing: Option<i32>) -> Result<&Survey> {
        if spacing.is_some_and(|km| !(4..=48).contains(&km)) {
            return Err("spacing_km must be 4..48".into());
        }
        if self.cores_file {
            if self.survey.is_none() {
                self.survey = Some(Survey::load(self.root, None, spacing)?);
            }
            if spacing.is_some_and(|km| !self.survey.as_ref().unwrap().has_spacing(km)) {
                return Err("spacing_km does not match the chemical survey".into());
            }
        } else {
            let km = spacing.unwrap_or(24);
            if self.survey.as_ref().is_none_or(|s| !s.has_spacing(km)) {
                let seed = self.region()?.s.seed;
                let path = self.root.join(format!("chemistry-{km}/cores.json"));
                if !path.try_exists()? {
                    return Err(format!(
                        "no survey at {km} km; run chemistry with spacing_km {km} first"
                    )
                    .into());
                }
                self.survey = Some(Survey::load(&path, Some(seed), Some(km))?);
            }
        }
        Ok(self.survey.as_ref().unwrap())
    }

    fn execute(&mut self, request: Request) -> Result<Value> {
        let root = self.root;
        match request {
            Request::Help {} => return Ok(help()),
            Request::Survey { spacing_km } => return Ok(self.survey(spacing_km)?.summary()),
            Request::Assay {
                metric,
                map,
                depth_m,
                limit,
                spacing_km,
            } => {
                return self.survey(spacing_km)?.assay(
                    &metric,
                    depth_m,
                    limit.unwrap_or(5),
                    map.unwrap_or(false),
                );
            }
            Request::Core {
                at_km,
                depth_m,
                bed,
                spacing_km,
            } => return self.survey(spacing_km)?.core(at_km, depth_m, bed),
            Request::Create { seed } => {
                if self.region.is_some() || root.try_exists()? {
                    return Err("create requires a new directory".into());
                }
                let s = super::super::generate(seed, root)?;
                let v = Voxels::new(Arc::new(s), Spec::default());
                let data = summary(&v);
                self.region = Some(v);
                return Ok(data);
            }
            _ => {}
        }
        let v = self.region()?;
        let s = &v.s;
        match request {
            Request::Help {}
            | Request::Create { .. }
            | Request::Survey { .. }
            | Request::Assay { .. }
            | Request::Core { .. } => unreachable!(),
            Request::Biomes {} => Ok(summary(v)),
            Request::Catchment { cell } => super::water::budget(s, valid(cell)?, None),
            Request::Irrigate {
                source,
                field,
                mm_year,
            } => super::water::budget(s, valid(source)?, Some((valid(field)?, mm_year))),
            Request::Find {
                biome,
                feature,
                near,
                limit,
            } => {
                let limit = limit.unwrap_or(5);
                if !(1..=100).contains(&limit) {
                    return Err("limit must be 1..100".into());
                }
                let cells = find(v, biome.as_deref(), feature, near)?;
                let hits: Vec<_> = cells.iter().take(limit).map(|&[x,y]| {
                    let c = s.cell(x,y);
                    let mut hit = json!({"cell":[x,y], "biome":c.cover.name(), "elevation_m":c.height,
                        "surface_rock":s.rock_under(x,y,0).name(), "rain_mm_year":c.rain,
                        "temperature_c":f64::from(c.warm)/10., "outflow_thousand_m3_year":c.river});
                    if let Some(f) = feature.filter(|f| f.is_cave()) {
                        hit["passage"] = f.passage(v, [x,y])
                            .map_or(Value::Null, |p| p.describe([x,y]));
                    }
                    hit
                }).collect();
                Ok(json!({"world":context::world(s),"total":cells.len(),"matches":hits}))
            }
            Request::Inspect { cell, depth_m } => {
                let cell = valid(cell)?;
                let depth = depth_m.unwrap_or(0);
                if !(0..=10000).contains(&depth) {
                    return Err("depth_m must be 0..10000".into());
                }
                let at = context::centre(cell);
                Ok(
                    json!({"world":context::world(s),"planet":context::location(root,s,at)?,
                    "anchor":context::inspect(v,at,depth)}),
                )
            }
            Request::Probe { points_m } => context::probe(v, &points_m),
            Request::Slice {
                out,
                origin_m,
                cell,
                biome,
                feature,
                near,
                step_m,
                side,
                bottom_m,
                surface,
            } => {
                if out.is_empty()
                    || out.len() > 64
                    || !out
                        .bytes()
                        .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'-' | b'_'))
                    || out == "planet"
                {
                    return Err("out must be a new name with 1..64 letters, digits, '_' or '-' (planet is reserved)".into());
                }
                let dir = root.join(&out);
                if dir.try_exists()? {
                    return Err("output already exists".into());
                }
                let cave = feature.filter(|f| f.is_cave());
                let side = side.unwrap_or(96);
                let step = step_m.unwrap_or(if cave.is_some() { 1 } else { 20 });
                if !(16..=192).contains(&side) || side % 2 != 0 || !(1..=100).contains(&step) {
                    return Err("use an even side of 16..192 and step_m of 1..100".into());
                }
                let (anchor_m, tile) = if let Some([x, y, z]) = origin_m {
                    if cell.is_some()
                        || biome.is_some()
                        || feature.is_some()
                        || near.is_some()
                        || bottom_m.is_some()
                    {
                        return Err(
                            "use origin_m alone, without cell, biome, feature, near or bottom_m"
                                .into(),
                        );
                    }
                    if !(-6000..=12000).contains(&z) {
                        return Err("origin_m altitude must be -6000..12000".into());
                    }
                    let tile = Tile::window(v, [x, y], step, side, Some(z))?;
                    let half = step * side as i32 / 2;
                    ([x + half, y + half], tile)
                } else {
                    if bottom_m.is_some_and(|b| !(-6000..=12000).contains(&b)) {
                        return Err("bottom_m must be -6000..12000".into());
                    }
                    let cell = match cell {
                        Some(c) if biome.is_none() && feature.is_none() && near.is_none() => {
                            valid(c)?
                        }
                        Some(_) => {
                            return Err(
                                "use cell alone or search by biome/feature and optional near"
                                    .into(),
                            );
                        }
                        None => find(v, biome.as_deref(), feature, near)?[0],
                    };
                    let bottom = match (cave, bottom_m) {
                        (Some(f), None) => {
                            let passage = f.passage(v, cell)
                                .ok_or("no matching passage at this cell centre; choose another cell or set bottom_m")?;
                            Some(passage.floor(step * side as i32))
                        }
                        _ => bottom_m,
                    };
                    let mut tile = Tile::sample(v, cell, step, side, bottom);
                    // A deep ocean or tall cliff may need a wider cube. Never
                    // change a caller's explicit resolution or vertical window.
                    if step_m.is_none() && bottom.is_none() {
                        for larger in [40, 60, 80, 100] {
                            if tile.is_ok() {
                                break;
                            }
                            tile = Tile::sample(v, cell, larger, side, None);
                        }
                    }
                    (context::centre(cell), tile?)
                };
                let cell = anchor_m.map(|m| m / 1000);
                let location = context::location(root, s, anchor_m)?;
                tile.save(v, anchor_m, &dir, surface.unwrap_or(false), location)?;
                let context: Value = serde_json::from_slice(&fs::read(dir.join("context.json"))?)?;
                Ok(json!({
                    "out":out, "cell":cell, "anchor_m":anchor_m, "glb_origin_m":context["glb_origin_m"],
                    "biome":s.cell(cell[0],cell[1]).cover.name(), "world":context["world"],
                    "planet":context["planet"], "min_m":tile.origin, "max_exclusive_m":context["max_exclusive_m"],
                    "side":side, "step_m":tile.step, "context":"context.json",
                    "locator":"locator.png", "tile":"tile.json", "blocks":"blocks.bin"
                }))
            }
            Request::Planet { face } => {
                let face = face.unwrap_or(32);
                if !(16..=planet::MAX_FACE).contains(&face) {
                    return Err("face must be 16..96".into());
                }
                let dir = root.join("planet");
                if dir.try_exists()? || root.join("planet.json").try_exists()? {
                    return Err("planet already exists".into());
                }
                let home = Cosmos::of_with(s.seed, Disc::Sossi2022).home;
                let p = Planet::new(
                    Globe::of_seed(s.seed, face),
                    Voxels::new(s.clone(), Spec::default()),
                    voxel_planet::Spec::default(),
                    home.core as f64,
                    voxel_planet::G_EARTH * home.gravity as f64 / 1000.,
                );
                planet::export(&dir, &p)?;
                Ok(
                    json!({"world":context::world(s),"face":face,"radius_m":p.radius_m,"manifest":"planet/planet.json","crust":"planet/crust.json"}),
                )
            }
            Request::Chemistry { spacing_km } => {
                let km = spacing_km.unwrap_or(24);
                let dir = format!("chemistry-{km}");
                super::super::chemistry::generate(s.seed, &km.to_string(), &root.join(&dir))?;
                Ok(
                    json!({"seed":s.seed,"spacing_km":km,"out":dir,"grid":"independent chemical simulation","cores":"cores.json","viewer":"chemistry.html"}),
                )
            }
        }
    }
    fn reply(&mut self, line: &str) -> Value {
        let mut id = Value::Null;
        let result = (|| -> Result<Value> {
            let mut input: Value = serde_json::from_str(line)?;
            if let Some(obj) = input.as_object_mut() {
                id = obj.remove("id").unwrap_or_default();
            }
            self.execute(serde_json::from_value(input)?)
        })();
        match result {
            Ok(result) => json!({"id":id,"ok":true,"result":result}),
            Err(error) => json!({"id":id,"ok":false,"error":error.to_string()}),
        }
    }
}

pub(crate) fn run(args: &[String]) -> Result<()> {
    if !(1..=2).contains(&args.len()) {
        return Err("usage: world-physics agent DIRECTORY|CORES.json [JSON]".into());
    }
    let mut session = Session {
        root: Path::new(&args[0]),
        region: None,
        cores_file: Path::new(&args[0]).is_file(),
        survey: None,
    };
    if let Some(input) = args.get(1) {
        let reply = session.reply(input);
        println!("{reply}");
        if reply["ok"] != true {
            return Err("request failed".into());
        }
    } else {
        let mut stdout = io::stdout().lock();
        for line in io::stdin().lock().lines() {
            writeln!(stdout, "{}", session.reply(&line?))?;
            stdout.flush()?;
        }
    }
    Ok(())
}
