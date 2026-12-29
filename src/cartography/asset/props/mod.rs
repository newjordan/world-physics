//! Small scenery has its own palette and scale. These stylised models are
//! optional art assets, independent of the simulation's material IDs.
mod grow;
mod habitat;

use super::{Result, Tile, mesh::Buffer, preview, vox};
use serde_json::{Value, json};
use std::{fs, path::Path};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Kind {
    Fir,
    Frost,
    Oak,
    Maple,
    Palm,
    Acacia,
    Shrub,
    Reed,
    Cactus,
    Granite,
    Basalt,
    Hoodoo,
}
use Kind::*;

const KINDS: [(Kind, &str, &str, f64); 12] = [
    (Fir, "fir", "Mountain fir", 0.64),
    (Frost, "frost", "Snow fir", 0.53),
    (Oak, "oak", "Moss oak", 0.68),
    (Maple, "maple", "Amber maple", 0.49),
    (Palm, "palm", "Fan palm", 0.44),
    (Acacia, "acacia", "Umbrella thorn", 0.46),
    (Shrub, "shrub", "Berry bush", 0.11),
    (Reed, "reed", "Marsh reeds", 0.085),
    (Cactus, "cactus", "Flowering cactus", 0.20),
    (Granite, "granite", "Granite outcrop", 0.19),
    (Basalt, "basalt", "Basalt columns", 0.35),
    (Hoodoo, "hoodoo", "Sandstone spire", 0.58),
];

struct Model {
    kind: Kind,
    id: &'static str,
    name: &'static str,
    pitch: f64,
    data: Tile,
}
impl Model {
    // Furthest corner of any ground voxel from the pivot. This bounds
    // the footprint in every orientation, including multi-root clusters.
    fn radius(&self) -> f64 {
        let n = self.data.n;
        let extent = |i: usize| ((i as f64 + 0.5) - n as f64 / 2.).abs() + 0.5;
        self.data.paint[..n * n]
            .iter()
            .enumerate()
            .filter(|(_, m)| **m != 0)
            .map(|(i, _)| libm::hypot(extent(i % n), extent(i / n)))
            .fold(0., f64::max)
            * self.pitch
    }
    fn append(&self, buf: &mut Buffer) -> (Value, usize) {
        let (primitive, count) = buf.prop(&self.data, self.pitch as f32, grow::color);
        (
            json!({"name":self.id,"primitives":[primitive],"extras":{"step_m":self.pitch}}),
            count,
        )
    }
    fn save(&self, dir: &Path) -> Result<Value> {
        let file = |ext: &str| dir.join(format!("{}.{}", self.id, ext));
        let mut buf = Buffer::default();
        let (mesh, quads) = self.append(&mut buf);
        let glb = buf.glb(
            vec![json!({"name":self.id,"mesh":0})],
            vec![mesh],
            materials(),
        );
        fs::write(file("glb"), glb)?;
        fs::write(file("vox"), vox::encode_with(&self.data, grow::color))?;
        preview::save_with(&self.data, &file("png"), grow::color)?;
        let n = self.data.n;
        let filled = self.data.paint.iter().filter(|&&b| b != 0).count();
        let height = 1 + self.data.paint.iter().rposition(|&b| b != 0).unwrap() / (n * n);
        Ok(
            json!({"id":self.id,"name":self.name,"side":n,"step_m":self.pitch,
            "height_blocks":height,"root_radius_m":self.radius(),"blocks":filled,"quads":quads}),
        )
    }
}

fn materials() -> Vec<Value> {
    vec![
        json!({"name":"Voxel colours","pbrMetallicRoughness":{"metallicFactor":0.0,"roughnessFactor":0.92}}),
    ]
}
fn models(seed: u32) -> Vec<Model> {
    KINDS
        .into_iter()
        .map(|(kind, id, name, pitch)| Model {
            kind,
            id,
            name,
            pitch,
            data: grow::make(kind, seed),
        })
        .collect()
}
fn library(dir: &Path, seed: u32, kit: &[Model]) -> Result<()> {
    let sub = dir.join("models");
    fs::create_dir(&sub)?;
    let catalog = kit
        .iter()
        .map(|m| m.save(&sub))
        .collect::<Result<Vec<_>>>()?;
    fs::write(
        dir.join("models.json"),
        serde_json::to_vec_pretty(&json!({
            "format":"world-physics-props-1","seed":seed,
            "glb_axes":["east","up","south"],"vox_axes":["east","north","up"],
            "origin":"base_center","models":catalog
        }))?,
    )?;
    fs::write(dir.join("LICENSE"), include_str!("../../../../LICENSE"))?;
    Ok(())
}

pub(crate) fn run(args: &[String]) -> Result<()> {
    if args[0] == "habitat" {
        return habitat::run(args);
    }
    if args.len() != 3 {
        return Err("usage: props SEED NEW_DIRECTORY".into());
    }
    let seed = args[1].parse()?;
    let dir = Path::new(&args[2]);
    if dir.try_exists()? {
        return Err("choose a new output directory".into());
    }
    fs::create_dir(dir)?;
    let kit = models(seed);
    library(dir, seed, &kit)?;
    println!("{} models · seed {seed} · {}", kit.len(), dir.display());
    Ok(())
}
