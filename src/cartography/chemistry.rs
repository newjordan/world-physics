//! A vertical section through each simulated chemical column. Keep the
//! established surface export separate. It also includes runtime timings.
use serde_json::{Value, json};
use std::{error::Error, fs, io::Write, path::Path, sync::Arc};
use world_physics::world::{
    chem::{
        phase, quench,
        realm::{self, Bed, Realm, Settings, World},
    },
    geology::EPOCHS,
};
use world_physics::{MAP_H, MAP_W};

type Result<T> = std::result::Result<T, Box<dyn Error>>;

fn solid_phases(bed: &Bed) -> Value {
    let mass = bed.layer.solid_mass_g();
    let mut phases = serde_json::Map::new();
    for &(mineral, n) in &bed.layer.phases {
        if n > 0 && mass > 0.0 {
            phases.insert(
                phase::name(mineral).to_string(),
                json!(n as f64 * phase::molar_mass(mineral) / mass),
            );
        }
    }
    Value::Object(phases)
}

fn glass_fraction(bed: &Bed) -> Option<f64> {
    let solid = bed.layer.solid_mass_g();
    if solid <= 0.0 {
        return None;
    }
    let Some(glass) = &bed.layer.glass else {
        return Some(0.0);
    };
    Some(quench::glass_mass_g(glass) / solid)
}

// Copy the printed figures so the viewer matches the realm file, without
// including runtime measurements or intermediate reservoirs.
pub(super) fn climate_history(realm: &Value) -> Result<Value> {
    let rows = realm["epoch_rows"]
        .as_array()
        .ok_or("missing epoch records")?;
    let mut history = Vec::with_capacity(rows.len());
    for row in rows {
        history.push(json!({
            "t":row["t"], "t_k_end":row["t_k_end"], "p_co2_ppm_end":row["p_co2_ppm_end"]
        }));
    }
    Ok(json!({"epoch_years":realm["settings"]["epoch_years"],"history":history}))
}

fn exports(r: &Realm) -> Result<(Value, Value)> {
    let mut data: Value = serde_json::from_str(&realm::to_json(r))?;
    let list = data["column_list"]
        .as_array_mut()
        .ok_or("missing column list")?;
    if list.len() != r.cols.len() {
        return Err("unexpected column count".into());
    }
    let mut cores = Vec::with_capacity(list.len());
    for (row, col) in list.iter_mut().zip(&r.cols) {
        if (row["x"].as_i64(), row["y"].as_i64()) != (Some(col.at.0 as i64), Some(col.at.1 as i64))
        {
            return Err("column coordinates disagree".into());
        }
        let mut stack = row["stack"].as_array().ok_or("missing stack")?.clone();
        if stack.len() != col.beds.len() {
            return Err("unexpected bed count".into());
        }
        // The simulation keeps the oldest bed first. The realm export
        // already lists them in drilling order, starting at the surface.
        for (entry, bed) in stack.iter_mut().zip(col.beds.iter().rev()) {
            if entry["born"] != bed.born || entry["name"] != realm::bed_name(bed) {
                return Err("bed order disagrees with the simulation".into());
            }
            entry["trace_ppm"] = serde_json::from_str(&realm::bed_trace_ppm_json(bed))?;
            entry["phase_fraction"] = solid_phases(bed);
            entry["glass_fraction"] = json!(glass_fraction(bed));
        }
        if let Some(surface) = stack.first() {
            if row["trace_ppm"] != surface["trace_ppm"] {
                return Err("surface trace readings disagree".into());
            }
            row["phase_fraction"] = surface["phase_fraction"].clone();
        }
        cores.push(json!({
            "x":row["x"], "y":row["y"], "elev_m":row["elev_m"],
            "crust":row["crust"], "drains":row["drains"], "stack":stack
        }));
    }
    let cores = json!({
        "format":"world-physics-cores-1","seed":r.seed,"grid_n":r.set.grid_n,
        "column_km2":r.set.column_km2,"epochs":data["epochs"],"version":data["version"],
        "climate":climate_history(&data)?, "columns":cores
    });
    Ok((data, cores))
}

fn viewer(cores: &str) -> String {
    include_str!("chemistry.html")
        .replace("__CORE_JS__", include_str!("cores.js"))
        .replace("__CORE_DATA__", &cores.replace('<', "\\u003c"))
}

pub(super) fn validate(data: &Value) -> Result<()> {
    if data["format"] != "world-physics-cores-1"
        || !data["seed"].is_u64()
        || !data["column_km2"].as_f64().is_some_and(|x| x > 0.0)
        || !data["version"].is_string()
    {
        return Err("expected a world-physics-cores-1 file".into());
    }
    let epochs = data["epochs"]
        .as_u64()
        .filter(|n| *n > 0)
        .ok_or("invalid epoch count")?;
    if let Some(climate) = data.get("climate") {
        let rows = climate["history"]
            .as_array()
            .ok_or("missing climate history")?;
        if epochs != rows.len() as u64
            || !climate["epoch_years"].as_f64().is_some_and(|x| x > 0.0)
            || rows.iter().enumerate().any(|(t, row)| {
                row["t"] != t
                    || !row["t_k_end"].as_f64().is_some_and(|x| x > 0.0)
                    || !row["p_co2_ppm_end"].as_f64().is_some_and(|x| x >= 0.0)
            })
        {
            return Err("invalid epoch history".into());
        }
    }
    let spacing = data["grid_n"]
        .as_i64()
        .filter(|n| (4..=48).contains(n))
        .ok_or("invalid spacing")?;
    let cols = data["columns"]
        .as_array()
        .filter(|a| !a.is_empty())
        .ok_or("missing cores")?;
    let x0 = cols[0]["x"].as_i64().ok_or("missing x")?;
    let y0 = cols[0]["y"].as_i64().ok_or("missing y")?;
    let width = cols.iter().take_while(|c| c["y"] == y0).count();
    if cols.len() % width != 0
        || !(0..i64::from(MAP_W)).contains(&x0)
        || !(0..i64::from(MAP_H)).contains(&y0)
    {
        return Err("invalid core grid".into());
    }
    for (i, col) in cols.iter().enumerate() {
        let x = x0 + (i % width) as i64 * spacing;
        let y = y0 + (i / width) as i64 * spacing;
        if col["x"] != x
            || col["y"] != y
            || x >= i64::from(MAP_W)
            || y >= i64::from(MAP_H)
            || !col["crust"].is_string()
            || !col["elev_m"].is_number()
        {
            return Err("invalid core coordinates or elevation".into());
        }
        for bed in col["stack"].as_array().ok_or("missing core log")? {
            if data.get("climate").is_some() && !bed["born"].as_u64().is_some_and(|t| t < epochs) {
                return Err("invalid bed epoch".into());
            }
            if !bed["name"].as_str().is_some_and(|s| !s.is_empty())
                || !bed["thickness_m"].as_f64().is_some_and(|m| m >= 0.0)
            {
                return Err("invalid bed name or thickness".into());
            }
            for key in ["trace_ppm", "phase_fraction"] {
                let readings = bed[key].as_object().ok_or("missing chemical readings")?;
                if readings
                    .iter()
                    .any(|(k, v)| k.is_empty() || !v.as_f64().is_some_and(|x| x >= 0.0))
                {
                    return Err("invalid chemical reading".into());
                }
            }
            let solids = bed["phase_fraction"].as_object().ok_or("missing phases")?;
            let glass = bed.get("glass_fraction").ok_or("missing glass fraction")?;
            if let Some(f) = glass.as_f64() {
                let total = f + solids.values().filter_map(Value::as_f64).sum::<f64>();
                if f < 0.0 || (total - 1.0).abs() > 1e-9 {
                    return Err("solid fractions do not sum to one".into());
                }
            } else if !glass.is_null() || !solids.is_empty() {
                return Err("invalid glass fraction".into());
            }
        }
    }
    Ok(())
}

/// Rebuild an offline atlas from either a full grid or a saved single core.
pub fn save_viewer(data: &Value, path: &Path) -> Result<()> {
    validate(data)?;
    let html = viewer(&serde_json::to_string(data)?);
    fs::File::create_new(path)?.write_all(html.as_bytes())?;
    Ok(())
}

pub fn generate(seed: u32, spacing: &str, dest: &Path) -> Result<()> {
    let grid_n: i32 = spacing.parse()?;
    if !(4..=48).contains(&grid_n) {
        return Err("choose a spacing of 4..48 km".into());
    }
    fs::create_dir(dest)?;
    let set = Settings {
        grid_n,
        ..Settings::default()
    };
    eprintln!("Preparing the planet for seed {seed} at {grid_n} km spacing");
    let world = Arc::new(World::of_seed(seed, &set));
    let mut r = Realm::new(world, &set).map_err(|e| format!("initialization: {e:?}"))?;
    eprintln!("Evolving {} columns of seed {seed}", r.cols.len());
    // Same step and record order as Realm::run, with progress on long runs.
    while r.t_next < EPOCHS {
        let row = r.step().map_err(|e| format!("evolution: {e:?}"))?;
        r.rows.push(row);
        eprintln!("Completed epoch {} of {EPOCHS}", r.t_next);
    }
    let (data, cores) = exports(&r)?;
    fs::write(dest.join("surface.png"), realm::surface_png(&r))?;
    fs::write(dest.join("realm.json"), serde_json::to_vec(&data)?)?;
    fs::write(dest.join("cores.json"), serde_json::to_vec(&cores)?)?;
    save_viewer(&cores, &dest.join("chemistry.html"))?;
    eprintln!("Open {}", dest.join("chemistry.html").display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use world_physics::world::{
        chem::{
            layer::{Glass, Layer, Origin},
            phase::Phase,
            realm::Kind,
        },
        matter::El,
    };

    fn example_bed() -> Bed {
        let mut layer = Layer::new(Origin::Intruded, 0);
        layer.add(Phase::Albite, 10).unwrap();
        layer
            .add_glass(&Glass::of_phase(Phase::Albite, 5).unwrap())
            .unwrap();
        Bed {
            layer,
            kind: Kind::Intrusive,
            born: 2,
            meta: None,
            no_assemblage: None,
        }
    }

    #[test]
    fn pore_fluid_contributes_to_element_mass_but_not_solid_fractions() {
        let mut bed = example_bed();
        let phases = solid_phases(&bed);
        assert!((phases["albite"].as_f64().unwrap() - 2.0 / 3.0).abs() < 1e-12);
        assert!((glass_fraction(&bed).unwrap() - 1.0 / 3.0).abs() < 1e-12);
        bed.layer.pore_water = 100;
        bed.layer.solutes[El::Cu as usize] = 1;
        let ppm: Value = serde_json::from_str(&realm::bed_trace_ppm_json(&bed)).unwrap();
        let expected = phase::atomic_weight(El::Cu).unwrap() * 1e6 / bed.layer.mass_g();
        assert_eq!(ppm.as_object().unwrap().len(), 14);
        assert!((ppm["Cu"].as_f64().unwrap() / expected - 1.0).abs() < 1e-6);
        assert_eq!(ppm["Au"], 0.0);
        assert_eq!(solid_phases(&bed), phases);
        assert!((glass_fraction(&bed).unwrap() - 1.0 / 3.0).abs() < 1e-12);
    }

    #[test]
    fn climate_follows_epoch_order_and_excludes_run_timings() {
        let row = json!({"t":0,"t_k_end":290.5,"p_co2_ppm_end":350.1,"one_water":{"secs":42}});
        let realm = json!({"settings":{"epoch_years":20000000},"epoch_rows":[row]});
        let climate = climate_history(&realm).unwrap();
        assert_eq!(
            climate,
            json!({"epoch_years":20000000,"history":[{"t":0,"t_k_end":290.5,"p_co2_ppm_end":350.1}]})
        );
    }

    #[test]
    fn validate_grid_and_embed_data_as_text() {
        let col = json!({"x":4,"y":4,"elev_m":21.5,"crust":"Terrane","stack":[
            {"name":"</script>","thickness_m":0.004,"trace_ppm":{"Cu":1.2},"phase_fraction":{},"glass_fraction":1.0}
        ]});
        let mut data = json!({"format":"world-physics-cores-1","seed":42,"version":"realm","grid_n":8,
            "epochs":24,"column_km2":1,"columns":[col]});
        validate(&data).unwrap();
        let html = viewer(&data.to_string());
        assert!(!html.contains("__CORE_"));
        let raw = html
            .split("id=\"cores\" type=\"application/json\">")
            .nth(1)
            .unwrap()
            .split("</script>")
            .next()
            .unwrap();
        assert_eq!(serde_json::from_str::<Value>(raw).unwrap(), data);
        data["climate"] =
            json!({"epoch_years":10,"history":[{"t":0,"t_k_end":280.0,"p_co2_ppm_end":0.0}]});
        assert!(validate(&data).is_err());
        data["epochs"] = json!(1);
        assert!(validate(&data).is_err());
        data["columns"][0]["stack"][0]["born"] = json!(0);
        validate(&data).unwrap();
        data["columns"][0]["stack"][0]["born"] = json!(1);
        assert!(validate(&data).is_err());
        data.as_object_mut().unwrap().remove("climate");
        data["columns"].as_array_mut().unwrap().push(col);
        assert!(validate(&data).is_err());
        data["columns"][1]["x"] = json!(12);
        validate(&data).unwrap();
        data["columns"][1]["stack"][0]["glass_fraction"] = json!(0.9);
        assert!(validate(&data).is_err());
        data["columns"][1]["stack"][0]["glass_fraction"] = json!(1.0);
        data["columns"][1]["stack"][0]["trace_ppm"]["Cu"] = json!(-1);
        assert!(validate(&data).is_err());
    }
}
