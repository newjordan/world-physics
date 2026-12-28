//! Generate a new eval world from the full chemical history. Outputs go to a new directory.
use serde_json::{Value, json};
use std::{fs, path::PathBuf, sync::Arc};
use world_physics::world::chem::{
    phase,
    realm::{self, Realm, Settings, World},
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let seed: u32 = args
        .next()
        .ok_or("usage: generate SEED SPACING NEW_DIRECTORY")?
        .parse()?;
    let grid_n: i32 = args.next().ok_or("missing spacing in km")?.parse()?;
    if !(4..=48).contains(&grid_n) {
        return Err("choose a spacing of 4..48 km".into());
    }
    let dest = PathBuf::from(args.next().ok_or("missing output directory")?);
    fs::create_dir(&dest)?;
    let set = Settings {
        grid_n,
        ..Settings::default()
    };
    let world = Arc::new(World::of_seed(seed, &set));
    let mut r = Realm::new(world, &set).map_err(|e| format!("initialization: {e:?}"))?;
    eprintln!("Evolving {} columns of seed {seed}", r.cols.len());
    r.run().map_err(|e| format!("evolution: {e:?}"))?;
    let mut data: Value = serde_json::from_str(&realm::to_json(&r))?;
    let list = data["column_list"]
        .as_array_mut()
        .ok_or("missing column list")?;
    assert_eq!(list.len(), r.cols.len());
    for (i, (row, col)) in list.iter_mut().zip(&r.cols).enumerate() {
        assert_eq!(
            (row["x"].as_i64(), row["y"].as_i64()),
            (Some(col.at.0 as i64), Some(col.at.1 as i64))
        );
        if let Some((bed, _)) = r.surface(i) {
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
            row["phase_fraction"] = Value::Object(phases);
        }
    }
    fs::write(dest.join("surface.png"), realm::surface_png(&r))?;
    fs::write(dest.join("realm.json"), serde_json::to_vec(&data)?)?;
    eprintln!("Saved {}", dest.display());
    Ok(())
}
